// firesel polygon overlay engine (pure C++, no R headers)
// -----------------------------------------------------------------------------
// Areas are computed by sweeping vertical slabs: between two consecutive
// x-events (vertices and edge crossings) no edges cross, so every region is a
// trapezoid whose area is exact up to floating-point rounding. Inside/outside
// is decided by parity (even-odd rule), so only sets of edges are needed: no
// ring order, no polygon repair. Vertical edges carry no information and are
// ignored.
//
// The study area is divided into index tiles purely for speed: edges are cut at
// tile borders and every tile is overlaid on its own. Tiles do not affect the
// result.
#ifndef FIRESEL_OVERLAY_H
#define FIRESEL_OVERLAY_H
#include <vector>
#include <utility>

namespace fv {

struct Seg  { double x1, y1, x2, y2; };            // any direction
struct LE   { double x1, y1, x2, y2; int layer; }; // x1 < x2
typedef std::pair<int, double> Base;               // (layer, x): parity toggle at the tile's lower side
struct Trap { double x1, b1, t1, x2, b2, t2; int tile; };
inline double trap_area(const Trap& t) { return 0.5 * ((t.t1 - t.b1) + (t.t2 - t.b2)) * (t.x2 - t.x1); }

struct Grid {
  double w, h;        // extent, origin (0, 0)
  int nx, ny;
  double tw, th;
  Grid(double w_, double h_, int nx_, int ny_)
    : w(w_), h(h_), nx(nx_), ny(ny_), tw(w_ / nx_), th(h_ / ny_) {}
  double xb(int c) const { return c >= nx ? w : c * tw; }
  double yb(int r) const { return r >= ny ? h : r * th; }
  int col(double x) const;
  int row(double y) const;
};

// One layer of a candidate shape. A point is in the candidate if, for some
// group, it is inside the group's positive layer and in none of its negative ones.
struct Layer { std::vector<Seg> segs; int group = 0; bool neg = false; };

struct TileContent { std::vector<LE> pieces; std::vector<Base> base; };

class Engine {
public:
  // segs/layer: landscape edges and their class (0..K-1). Where classes
  // overlap the lowest class index wins.
  Engine(const Grid& g, int K, const std::vector<Seg>& segs, const std::vector<int>& layer);
  // landscape = one class covering the whole extent
  explicit Engine(const Grid& g);

  const Grid G;
  const int K;
  double total = 0;                 // study area
  double left = 0;                  // study area not yet burned

  void reset();                     // remove all burned areas

  // Overlays a candidate shape with the unburned study area. Returns the area
  // available to it; adds it per class to 'area' (if given) and appends the
  // pieces to 'out' (if given). 'missing' receives the part of the candidate
  // (inside the extent) that is not available; stops early when it exceeds
  // 'max_missing' (if >= 0).
  double eval(const std::vector<Layer>& cand, double* area, std::vector<Trap>* out,
              double* missing = nullptr, double max_missing = -1);
  void burn(const std::vector<Trap>& traps);   // pieces from eval() on this engine

  int class_at(double x, double y) const;      // -1 outside the study area
  bool burned_at(double x, double y) const;
  bool any_burned() const { return !touched_.empty(); }

  const std::vector<std::pair<int, double>>& tile_areas(int t) const { return lt_[t].areas; }
  double tile_total(int t) const { return lt_[t].tot; }

private:
  struct LTile : TileContent { std::vector<std::pair<int, double>> areas; double tot = 0; };
  std::vector<LTile> lt_;
  std::vector<std::vector<LE>> burned_;
  std::vector<int> touched_;
  std::vector<int> slot_of_;                 // candidate binning
  std::vector<TileContent> slots_;
  std::vector<int> slot_tile_;

  // scratch for overlay()
  std::vector<LE> P_;
  std::vector<double> xs_;
  std::vector<Base> B_;
  struct Act { double ym, yl, yr; int id, layer; };
  std::vector<Act> act_;
  std::vector<char> par_, par0_;
  struct Open { Trap t; int bot, top; };
  std::vector<Open> open_, next_;

  void finish_tiles();
  void overlay(int t, const TileContent& ct, const std::vector<Layer>* meta, int nl,
               double* area, double& avail, double& miss, std::vector<Trap>* out);
};

} // namespace fv
#endif
