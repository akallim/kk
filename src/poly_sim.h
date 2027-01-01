// firesel null models. Two families:
//  GeoSim   - blocks, circles, shift, fractal holes: real polygons
//  GrainSim - Scott clusters, walks, random points: fires made of square
//             patches ("grains"); the area of every class inside every grain
//             comes from the exact overlay, and the last grain of a fire burns
//             only partly so that burned areas are exact.
// Algorithms follow firesel's core.cpp (the raster version).
#ifndef FIRESEL_SIM_H
#define FIRESEL_SIM_H
#include "overlay.h"

namespace fv {

enum Boundary { CLIP = 0, TORUS = 1, RELOCATE = 2 };
enum Method { ONE_BLOCK = 0, BLOCKS, ONE_CIRCLE, CIRCLES, SCOTT_GRADIENT, SCOTT_UNIFORM,
              ONE_WALK, WALKS, ONE_CLUSTERED_WALK, CLUSTERED_WALKS, RANDOM_POINTS,
              SHIFT, FRACTAL_HOLES };
inline bool is_geometric(int m) { return m <= CIRCLES || m >= SHIFT; }

struct Rng {
  virtual ~Rng() {}
  virtual double unif() = 0;
  int below(int n) { if (n <= 1) return 0; int k = static_cast<int>(unif() * n); return k >= n ? n - 1 : k; }
};

struct Params {
  double clustered_walk_k = 2, scott_min_density = 0.3, scott_density = 0.4;
  int max_tries = 1000, walk_stuck = 1000, clustered_walk_stuck = 200;
  long long max_idle_steps = 1000000;
  double fit_tolerance = 0.001;  // fraction of a fire that may be left unplaced
  int rotation = 0;              // shift: 0 any angle, 1 quarter turns, 2 none
  bool reflect = true;           // shift: mirror images
  double grain = 1;              // first hole radius = 2 grains, growing by 1
};

struct Shape { std::vector<Seg> segs; double w = 0, h = 0, area = 0; }; // lower-left corner at 0, 0

struct Piece { int id; Trap t; };                  // burned piece (geometric models)
struct CellUse { int cell, id; double frac; };     // burned grain

class GeoSim {
public:
  GeoSim(Engine& E, const std::vector<Shape>& fires, int boundary, const Params& P, Rng& rng)
    : E_(E), F_(fires), bnd_(boundary), P_(P), rng_(rng) {}
  void run(int method, double* area, std::vector<Piece>* keep);
  double placed = 0, requested = 0;
private:
  Engine& E_;
  const std::vector<Shape>& F_;
  int bnd_;
  Params P_;
  Rng& rng_;
  std::vector<Trap> tr_;
  double* area_ = nullptr;
  std::vector<Piece>* keep_ = nullptr;

  void commit(const std::vector<Trap>& tr, int id);
  std::vector<Layer> layers(const std::vector<Seg>& s) const;
  void orientation(double& a, double& b, double& c, double& d);
  Shape orient(const Shape& S);
  void grow(bool disc, double A, int id);
  void shift(const Shape& S, int id);
  void holes(const Shape& S, int id);
  void relocate(const Shape& S, int id, bool turn);
  void cut_holes(Engine& E, std::vector<Trap>& rem, double ox, double oy, double w, double h,
                 double target, bool torus);
};

class GrainSim {
public:
  // tot[c]: study area inside grain c; area of a whole grain = full
  GrainSim(int nc, int nr, double full, const std::vector<double>& tot,
           const std::vector<double>& fire_area, int boundary, const Params& P, Rng& rng);
  void run(int method);
  const std::vector<CellUse>& used() const { return used_; }
  const std::vector<double>& frac() const { return occ_; }
  double placed = 0, requested = 0;
private:
  struct Plane;
  int nc_, nr_;
  double full_;
  const std::vector<double>& tot_;
  const std::vector<double>& A_;
  int bnd_;
  Params P_;
  Rng& rng_;
  std::vector<double> occ_, tmpl_;
  std::vector<int> visit_, av_;
  int stamp_ = 0;
  double left_ = 0, total_ = 0;
  long long nfree_ = 0, nvalid_ = 0;
  std::vector<CellUse> used_;

  bool jump(Plane& P, int& x, int& y);
  int seed();
  void disc(Plane& P, int x, int y, double A, int scott);
  void walk(Plane& P, int x, int y, double A);
  void clustered(Plane& P, int x, int y, double A);
  void random_points();
  void one(int method, double A, int id);
  void relocate(const std::vector<CellUse>& cells, double A, int id);
};

Shape shape_from_segs(const std::vector<Seg>& s, double area);

} // namespace fv
#endif
