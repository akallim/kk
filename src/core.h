// firesel simulation core
// -----------------------------------------------------------------------------
// Pure C++ (no R headers) so that it can be compiled and tested on its own.
// The R package talks to it through rcpp_glue.cpp.
//
// Ported from the Borland C++ programs Project2_t_h2.cpp (StudyArea_irreg /
// StudyArea_reg_both) and Project3h.cpp (StudyArea_irreg_torus).
//
// Grid convention: cells are numbered row by row from the top-left corner,
// cell = x + y * ncol (x = column, y = row), exactly as in an ESRI ASCII grid
// and as returned by terra::values().
// -----------------------------------------------------------------------------
#ifndef FIRESEL_CORE_H
#define FIRESEL_CORE_H

#include <vector>
#include <functional>

namespace firesel {

// Boundary treatment ----------------------------------------------------------
//  CLIP     : original torus = 0. Fires stop at the grid edge / no-data cells.
//  TORUS    : original torus = 1. The rectangle wraps around (left<->right,
//             top<->bottom). Meaningful for rectangular study areas.
//  RELOCATE : the StudyArea_irreg_torus version. A fire shape is built in an
//             empty template plane, stamped onto the study area, and the parts
//             that fall on no-data, outside the grid or on another fire are
//             stamped again at new random positions until all of it is placed.
enum Boundary { CLIP = 0, TORUS = 1, RELOCATE = 2 };

enum Method {
  ONE_BLOCK = 0, BLOCKS, ONE_CIRCLE, CIRCLES, SCOTT_GRADIENT, SCOTT_UNIFORM,
  ONE_WALK, WALKS, ONE_CLUSTERED_WALK, CLUSTERED_WALKS, RANDOM_POINTS,
  SHIFT, FRACTAL_HOLES, N_METHODS
};

// Random numbers: the R package plugs in R's generator (set.seed works),
// the stand-alone tests plug in std::mt19937.
struct Rng {
  virtual ~Rng() {}
  virtual double unif() = 0;              // uniform on [0, 1)
  int below(int n) {                      // uniform integer 0 .. n-1
    if (n <= 1) return 0;
    int k = static_cast<int>(unif() * n);
    return k >= n ? n - 1 : k;
  }
};

struct Params {
  double clustered_walk_k = 2.0;   // original 'syntelesthsnikos'
  double scott_min_density = 0.3;  // original 'mindensity'
  double scott_density = 0.4;      // original 'unifdensity'
  int max_tries = 1000;            // placement attempts (shift, holes, relocate)
  int walk_stuck = 1000;           // random walk: no-data steps before a jump
  int clustered_walk_stuck = 200;  // clustered walk: no-data steps before a jump
  long long max_idle_steps = 1000000; // walk steps without burning before a forced jump
};

// Shape of one observed fire: its cells relative to the top-left corner of its
// bounding box (w columns x h rows).
struct Shape {
  int w = 0, h = 0;
  std::vector<int> dx, dy;
  int size() const { return static_cast<int>(dx.size()); }
};

struct Landscape {
  int ncol = 0, nrow = 0;
  std::vector<int> cls;   // class index 0..nclass-1, or -1 outside study area
  int nclass = 0;
  long long nvalid = 0;   // number of cells inside the study area
};

Landscape make_landscape(int ncol, int nrow, const std::vector<int>& cls);

// fire_id: 0 = unburned, 1..nfires = fire identity
std::vector<Shape> extract_shapes(int ncol, int nrow,
                                  const std::vector<int>& fire_id, int nfires);

// Labels connected patches of burned cells (burned != 0) as fires 1..n.
// directions: 4 (rook) or 8 (queen). Returns the number of patches.
int label_patches(int ncol, int nrow, const std::vector<int>& burned,
                  int directions, std::vector<int>& fire_id);

// Number of burned cells (burned > 0) per class
std::vector<double> class_counts(const Landscape& L, const std::vector<int>& burned);

// Moran's I and semivariance of the burned / unburned pattern -----------------
// For each lag L the neighbours of a cell are:
//   ring == false : the unit offsets (odx, ody) multiplied by L
//                   (queen = the 8 offsets of the original code)
//   ring == true  : every cell whose distance d satisfies L-0.5 < d <= L+0.5
// Only pairs of cells that are both inside the study area are used; there is
// no wrapping. Each pattern uses its own mean.
struct Autocorr {
  std::vector<double> moran, semivar, npairs;
};
Autocorr autocorrelation(const Landscape& L, const std::vector<int>& burned,
                         const std::vector<int>& lags,
                         const std::vector<int>& odx, const std::vector<int>& ody,
                         bool ring);

// The simulator ---------------------------------------------------------------
class Simulator {
public:
  Simulator(const Landscape& L, const std::vector<Shape>& shapes,
            Boundary b, const Params& p, Rng& rng);

  // Generates one random pattern. Afterwards burned() holds 0 for unburned
  // cells and the (simulated) fire id for burned cells.
  void run(Method m);

  const std::vector<int>& burned() const { return burned_; }
  long long placed() const { return placed_; }       // cells burned
  long long requested() const { return requested_; } // cells that should burn

private:
  struct Plane;  // a grid fires are drawn on (the landscape or a template)

  const Landscape& L_;
  const std::vector<Shape>& shapes_;
  Boundary bnd_;
  Params P_;
  Rng& rng_;

  std::vector<int> burned_;   // landscape occupancy
  std::vector<int> tmpl_;     // template plane occupancy (RELOCATE)
  std::vector<int> visit_;    // visit stamps (Scott)
  int visit_stamp_ = 0;
  long long navail_ = 0;      // available cells left on the landscape
  long long placed_ = 0, requested_ = 0;

  // generators: draw one fire of 'size' cells with identity 'id' on plane P,
  // appending the cells used to 'cells'. Return number of cells drawn.
  long long grow_block(Plane& P, int x0, int y0, int size, int id, std::vector<int>& cells);
  long long grow_disc(Plane& P, int x0, int y0, int size, int id, std::vector<int>& cells,
                      int scott);  // scott: 0 circle, 1 gradient, 2 uniform
  long long walk(Plane& P, int x0, int y0, int size, int id, std::vector<int>& cells);
  long long clustered_walk(Plane& P, int x0, int y0, int size, int id, std::vector<int>& cells);
  long long fractal_holes(Plane& P, const Shape& S, int size, int id, std::vector<int>& cells,
                          bool at_origin);

  bool jump(Plane& P, int& x, int& y);
  int random_available_cell();
  void generate_one(Method m, int size, int id, const Shape* S);
  void stamp_relocate(const Shape& S, int id, bool orient);
  void shift_fire(const Shape& S, int id);
  void random_points();
};

const char* method_name(int m);

} // namespace firesel
#endif
