// firesel simulation core -- see core.h for conventions.
//
// Changes relative to the original Borland code (bug fixes; the algorithms of
// the null models are kept):
//  * all counters are initialised;
//  * seed cells must be unburned study-area cells (no double counting);
//  * every loop that could run forever is bounded; if a fire cannot be placed
//    completely the shortfall is reported (placed() < requested());
//  * fractal holes: holes wrap consistently inside the fire's bounding box and
//    never index outside the grid; no division by zero for 1-cell-wide fires;
//  * the clustered walk burns the cell it jumps to in both boundary modes;
//  * RELOCATE: each fire is built in its own empty template, and fragments are
//    re-placed uniformly over all positions that overlap the grid (the
//    original only placed the fragment's corner inside the grid, which
//    under-sampled the left and top edges);
//  * Moran's I uses the same neighbourhood for observed and simulated patterns
//    and each pattern's own mean.
#include "core.h"
#include <algorithm>
#include <cmath>
#include <climits>

namespace firesel {

static const char* kMethodNames[N_METHODS] = {
  "one_block", "blocks", "one_circle", "circles", "scott_gradient",
  "scott_uniform", "one_walk", "walks", "one_clustered_walk",
  "clustered_walks", "random_points", "shift", "fractal_holes"
};
const char* method_name(int m) {
  return (m >= 0 && m < N_METHODS) ? kMethodNames[m] : "unknown";
}

static int isqrt(long long v) {
  if (v <= 0) return 0;
  long long r = static_cast<long long>(std::sqrt(static_cast<double>(v)));
  while (r * r > v) --r;
  while ((r + 1) * (r + 1) <= v) ++r;
  return static_cast<int>(r);
}

static inline int pmod(int a, int n) { int r = a % n; return r < 0 ? r + n : r; }

// 8 orientations of a w x h shape (the dihedral group used by 'shift')
static inline void orient_cell(int o, int dx, int dy, int w, int h, int& u, int& v) {
  switch (o) {
  case 0: u = dx;         v = dy;         break;  // as observed
  case 1: u = dx;         v = h - 1 - dy; break;  // flipped vertically
  case 2: u = w - 1 - dx; v = h - 1 - dy; break;  // rotated 180
  case 3: u = w - 1 - dx; v = dy;         break;  // flipped horizontally
  case 4: u = dy;         v = dx;         break;  // transposed
  case 5: u = h - 1 - dy; v = w - 1 - dx; break;  // anti-transposed
  case 6: u = h - 1 - dy; v = dx;         break;  // rotated 90
  default: u = dy;        v = w - 1 - dx; break;  // rotated 270
  }
}

// -----------------------------------------------------------------------------
Landscape make_landscape(int ncol, int nrow, const std::vector<int>& cls) {
  Landscape L;
  L.ncol = ncol; L.nrow = nrow; L.cls = cls;
  L.nclass = 0; L.nvalid = 0;
  for (int c : cls) {
    if (c >= 0) { ++L.nvalid; if (c + 1 > L.nclass) L.nclass = c + 1; }
  }
  return L;
}

std::vector<Shape> extract_shapes(int ncol, int nrow,
                                  const std::vector<int>& fire_id, int nfires) {
  std::vector<int> xmin(nfires, INT_MAX), xmax(nfires, -1),
                   ymin(nfires, INT_MAX), ymax(nfires, -1);
  for (int y = 0; y < nrow; ++y)
    for (int x = 0; x < ncol; ++x) {
      int f = fire_id[x + y * ncol];
      if (f < 1 || f > nfires) continue;
      --f;
      xmin[f] = std::min(xmin[f], x); xmax[f] = std::max(xmax[f], x);
      ymin[f] = std::min(ymin[f], y); ymax[f] = std::max(ymax[f], y);
    }
  std::vector<Shape> S(nfires);
  for (int f = 0; f < nfires; ++f)
    if (xmax[f] >= 0) { S[f].w = xmax[f] - xmin[f] + 1; S[f].h = ymax[f] - ymin[f] + 1; }
  for (int y = 0; y < nrow; ++y)
    for (int x = 0; x < ncol; ++x) {
      int f = fire_id[x + y * ncol];
      if (f < 1 || f > nfires) continue;
      --f;
      S[f].dx.push_back(x - xmin[f]);
      S[f].dy.push_back(y - ymin[f]);
    }
  return S;
}

int label_patches(int ncol, int nrow, const std::vector<int>& burned,
                  int directions, std::vector<int>& fire_id) {
  const int m = ncol * nrow;
  fire_id.assign(m, 0);
  std::vector<int> stack;
  int n = 0;
  for (int s = 0; s < m; ++s) {
    if (burned[s] == 0 || fire_id[s] != 0) continue;
    fire_id[s] = ++n;
    stack.push_back(s);
    while (!stack.empty()) {
      const int c = stack.back(); stack.pop_back();
      const int x = c % ncol, y = c / ncol;
      for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
          if (dx == 0 && dy == 0) continue;
          if (directions == 4 && dx != 0 && dy != 0) continue;
          const int xx = x + dx, yy = y + dy;
          if (xx < 0 || yy < 0 || xx >= ncol || yy >= nrow) continue;
          const int cc = xx + yy * ncol;
          if (burned[cc] != 0 && fire_id[cc] == 0) { fire_id[cc] = n; stack.push_back(cc); }
        }
    }
  }
  return n;
}

std::vector<double> class_counts(const Landscape& L, const std::vector<int>& burned) {
  std::vector<double> n(L.nclass, 0.0);
  for (size_t c = 0; c < burned.size(); ++c)
    if (burned[c] > 0 && L.cls[c] >= 0) n[L.cls[c]] += 1.0;
  return n;
}

// -----------------------------------------------------------------------------
Autocorr autocorrelation(const Landscape& L, const std::vector<int>& burned,
                         const std::vector<int>& lags,
                         const std::vector<int>& odx, const std::vector<int>& ody,
                         bool ring) {
  const int nc = L.ncol, nr = L.nrow;
  const size_t m = static_cast<size_t>(nc) * nr;
  std::vector<signed char> v(m, -1);
  double n = 0, B = 0;
  for (size_t c = 0; c < m; ++c)
    if (L.cls[c] >= 0) { v[c] = burned[c] > 0 ? 1 : 0; n += 1; B += v[c]; }
  const double mean = n > 0 ? B / n : 0;
  const double ssq = B * (1 - mean) * (1 - mean) + (n - B) * mean * mean;

  Autocorr A;
  A.moran.assign(lags.size(), NAN);
  A.semivar.assign(lags.size(), NAN);
  A.npairs.assign(lags.size(), 0);

  std::vector<int> ox, oy;
  for (size_t k = 0; k < lags.size(); ++k) {
    const int lag = lags[k];
    ox.clear(); oy.clear();
    if (ring) {
      const double lo = (lag - 0.5) * (lag - 0.5), hi = (lag + 0.5) * (lag + 0.5);
      for (int dx = -lag - 1; dx <= lag + 1; ++dx)
        for (int dy = -lag - 1; dy <= lag + 1; ++dy) {
          double d2 = double(dx) * dx + double(dy) * dy;
          if (d2 > lo && d2 <= hi) { ox.push_back(dx); oy.push_back(dy); }
        }
    } else {
      for (size_t j = 0; j < odx.size(); ++j) {
        if (odx[j] == 0 && ody[j] == 0) continue;
        ox.push_back(odx[j] * lag); oy.push_back(ody[j] * lag);
      }
    }
    double W = 0, num = 0, sv = 0;
    for (int y = 0; y < nr; ++y)
      for (int x = 0; x < nc; ++x) {
        const signed char xi = v[x + static_cast<size_t>(y) * nc];
        if (xi < 0) continue;
        const double di = xi - mean;
        for (size_t j = 0; j < ox.size(); ++j) {
          const int xx = x + ox[j], yy = y + oy[j];
          if (xx < 0 || yy < 0 || xx >= nc || yy >= nr) continue;
          const signed char xj = v[xx + static_cast<size_t>(yy) * nc];
          if (xj < 0) continue;
          W += 1; num += di * (xj - mean);
          if (xi != xj) sv += 1;
        }
      }
    A.npairs[k] = W;
    if (W > 0) {
      if (ssq > 0) A.moran[k] = n * num / (W * ssq);
      A.semivar[k] = sv / (2.0 * W);
    }
  }
  return A;
}

// -----------------------------------------------------------------------------
struct Simulator::Plane {
  int nc, nr;
  bool wrap;
  const std::vector<int>* cls;  // nullptr: every cell is valid (template)
  std::vector<int>* occ;
  long long* navail;            // nullptr for the template

  bool map(int x, int y, int& c) const {
    if (wrap) { x = pmod(x, nc); y = pmod(y, nr); }
    else if (x < 0 || y < 0 || x >= nc || y >= nr) return false;
    c = x + y * nc;
    return true;
  }
  bool valid(int c) const { return !cls || (*cls)[c] >= 0; }
  bool avail(int c) const { return valid(c) && (*occ)[c] == 0; }
  void take(int c, int id, std::vector<int>& cells) {
    (*occ)[c] = id; if (navail) --*navail; cells.push_back(c);
  }
  void release(int c) { (*occ)[c] = 0; if (navail) ++*navail; }
};

Simulator::Simulator(const Landscape& L, const std::vector<Shape>& shapes,
                     Boundary b, const Params& p, Rng& rng)
  : L_(L), shapes_(shapes), bnd_(b), P_(p), rng_(rng) {
  const size_t m = static_cast<size_t>(L.ncol) * L.nrow;
  burned_.assign(m, 0);
  visit_.assign(m, 0);
  if (b == RELOCATE) tmpl_.assign(m, 0);
  if (P_.max_tries < 1) P_.max_tries = 1;
}

int Simulator::random_available_cell() {
  if (navail_ <= 0) return -1;
  const int nc = L_.ncol, nr = L_.nrow;
  for (int t = 0; t < 100000; ++t) {
    int c = rng_.below(nc) + rng_.below(nr) * nc;
    if (L_.cls[c] >= 0 && burned_[c] == 0) return c;
  }
  // very few cells left: choose uniformly among them
  std::vector<int> av;
  for (size_t c = 0; c < burned_.size(); ++c)
    if (L_.cls[c] >= 0 && burned_[c] == 0) av.push_back(static_cast<int>(c));
  if (av.empty()) return -1;
  return av[rng_.below(static_cast<int>(av.size()))];
}

// Nearest available cell, searched in growing squares (x-r, x+r] in the order
// of the original code. Returns false if there is none.
bool Simulator::jump(Plane& P, int& x, int& y) {
  if (P.navail && *P.navail <= 0) return false;
  const int rmax = std::max(P.nc, P.nr) + 1;
  int c;
  for (int r = 1; r <= rmax; ++r) {
    for (int ix = x + r; ix >= x - r + 1; --ix) {
      const bool edge = (ix == x + r || ix == x - r + 1);
      if (edge) {
        for (int iy = y + r; iy >= y - r + 1; --iy)
          if (P.map(ix, iy, c) && P.avail(c)) { x = c % P.nc; y = c / P.nc; return true; }
      } else {
        if (P.map(ix, y + r, c) && P.avail(c)) { x = c % P.nc; y = c / P.nc; return true; }
        if (P.map(ix, y - r + 1, c) && P.avail(c)) { x = c % P.nc; y = c / P.nc; return true; }
      }
    }
  }
  return false;
}

// ONE BLOCK / BLOCKS: a square grown ring by ring around the seed ------------
long long Simulator::grow_block(Plane& P, int x0, int y0, int size, int id,
                                std::vector<int>& cells) {
  int c;
  if (!P.map(x0, y0, c) || !P.avail(c)) return 0;
  P.take(c, id, cells);
  long long n = 1;
  auto tryc = [&](int ix, int iy) {
    if (n < size && P.map(ix, iy, c) && P.avail(c)) { P.take(c, id, cells); ++n; }
  };
  const int smax = P.nc + P.nr + 2;
  for (int s = 1; n < size && s <= smax; ++s) {
    // square [x0-s, x0+s) minus the previous square [x0-s+1, x0+s-1)
    for (int ix = x0 - s; ix <= x0 + s - 1 && n < size; ++ix) {
      if (ix == x0 - s || ix == x0 + s - 1) {
        for (int iy = y0 - s; iy <= y0 + s - 1 && n < size; ++iy) tryc(ix, iy);
      } else {
        tryc(ix, y0 - s); tryc(ix, y0 + s - 1);
      }
    }
  }
  return n;
}

// ONE CIRCLE / CIRCLES / SCOTT-NEYMAN: a disc grown band by band --------------
// scott = 0 : circle (every available cell in the disc burns)
// scott = 1 : density starts at 1 and decreases by 0.01 per step after step 4
//             down to scott_min_density
// scott = 2 : constant density scott_density
long long Simulator::grow_disc(Plane& P, int x0, int y0, int size, int id,
                               std::vector<int>& cells, int scott) {
  int c;
  if (!P.map(x0, y0, c) || !P.avail(c)) return 0;
  if (visit_stamp_ == INT_MAX) { std::fill(visit_.begin(), visit_.end(), 0); visit_stamp_ = 0; }
  const int stamp = ++visit_stamp_;
  visit_[c] = stamp;
  P.take(c, id, cells);
  long long n = 1;
  double density = (scott == 2) ? P_.scott_density : 1.0;
  const int smax = P.nc + P.nr + 2;
  for (int s = 1; n < size && s <= smax; ++s) {
    const long long s2 = 1LL * s * s, p2 = 1LL * (s - 1) * (s - 1);
    for (int dx = -s; dx <= s - 1 && n < size; ++dx) {
      const long long r = s2 - 1LL * dx * dx;
      if (r < 0) continue;
      const int b = isqrt(r);
      const int lo = std::max(-s, -b), hi = std::min(s - 1, b);
      // cells already covered at step s-1 (inside the previous square and disc)
      int elo = 1, ehi = 0;
      if (s >= 2 && dx >= -(s - 1) && dx <= s - 2) {
        const long long r2 = p2 - 1LL * dx * dx;
        if (r2 >= 0) {
          const int b2 = isqrt(r2);
          elo = std::max(-(s - 1), -b2); ehi = std::min(s - 2, b2);
        }
      }
      for (int dy = lo; dy <= hi && n < size; ++dy) {
        if (dy >= elo && dy <= ehi) { dy = ehi; continue; }
        if (!P.map(x0 + dx, y0 + dy, c)) continue;
        if (scott == 0) {
          if (P.avail(c)) { P.take(c, id, cells); ++n; }
        } else {
          if (visit_[c] == stamp) continue;  // each cell gets one chance
          visit_[c] = stamp;
          if (rng_.unif() < density && P.avail(c)) { P.take(c, id, cells); ++n; }
        }
      }
    }
    if (scott == 1) {
      if (density > P_.scott_min_density) { if (s + 1 > 4) density -= 0.01; }
      else density = P_.scott_min_density;
    }
  }
  return n;
}

// ONE RANDOM WALK / RANDOM WALKS -------------------------------------------------
long long Simulator::walk(Plane& P, int x, int y, int size, int id,
                          std::vector<int>& cells) {
  int c;
  if (!P.map(x, y, c) || !P.avail(c)) return 0;
  P.take(c, id, cells);
  long long n = 1, stuck = 0, idle = 0;
  while (n < size) {
    // step in each direction: -1 (p=.25), 0 (p=.5), +1 (p=.25), as original
    const int dx = static_cast<int>(rng_.unif() * 4.0 - 2.0);
    const int dy = static_cast<int>(rng_.unif() * 4.0 - 2.0);
    if (P.map(x + dx, y + dy, c)) {
      if (P.valid(c)) {
        if (P.avail(c)) { P.take(c, id, cells); ++n; stuck = 0; idle = 0; }
        else ++idle;
        x = c % P.nc; y = c / P.nc;
      } else { ++stuck; ++idle; }
    } else ++idle;
    if (n < size && (stuck > P_.walk_stuck || idle > P_.max_idle_steps)) {
      if (!jump(P, x, y)) break;   // nothing left to burn
      idle = 0;
    }
  }
  return n;
}

// ONE CLUSTERED WALK / CLUSTERED WALKS ('Nikos walk') ---------------------------
// Each of the 8 neighbours is chosen with weight 1 + k + (number of burned
// cells in the neighbour's 3x3 window); larger k -> closer to a random walk.
long long Simulator::clustered_walk(Plane& P, int x, int y, int size, int id,
                                    std::vector<int>& cells) {
  int c;
  if (!P.map(x, y, c) || !P.avail(c)) return 0;
  P.take(c, id, cells);
  long long n = 1, stuck = 0, idle = 0;
  const double k = P_.clustered_walk_k;
  double w[3][3];
  while (n < size) {
    double total = 0;
    for (int i = -1; i <= 1; ++i)
      for (int j = -1; j <= 1; ++j) {
        double cnt = 1;
        if (!(i == 0 && j == 0)) {
          for (int ii = -1; ii <= 1; ++ii)
            for (int jj = -1; jj <= 1; ++jj)
              if (P.map(x + i + ii, y + j + jj, c) && (*P.occ)[c] > 0) cnt += 1;
          cnt += k;
          total += cnt;
        } else cnt = 0;
        w[i + 1][j + 1] = cnt;
      }
    double r = rng_.unif() * total, cum = 0;
    int si = 0, sj = 0;
    bool found = false;
    for (int i = 0; i < 3 && !found; ++i)
      for (int j = 0; j < 3 && !found; ++j) {
        cum += w[i][j];
        if (w[i][j] > 0 && r < cum) { si = i; sj = j; found = true; }
      }
    if (!found) { si = 2; sj = 2; }
    if (P.map(x + si - 1, y + sj - 1, c)) {
      if (P.valid(c)) {
        if (P.avail(c)) { P.take(c, id, cells); ++n; stuck = 0; idle = 0; }
        else ++idle;
        x = c % P.nc; y = c / P.nc;
      } else { ++stuck; ++idle; }
    } else ++idle;
    if (n < size && (stuck > P_.clustered_walk_stuck || idle > P_.max_idle_steps)) {
      if (!jump(P, x, y)) break;
      c = x + y * P.nc;
      if (P.avail(c)) { P.take(c, id, cells); ++n; }
      stuck = 0; idle = 0;
    }
  }
  return n;
}

// FRACTAL HOLES: fill the fire's bounding box, then cut circular holes ---------
long long Simulator::fractal_holes(Plane& P, const Shape& S, int size, int id,
                                   std::vector<int>& cells, bool at_origin) {
  const int w = S.w, h = S.h;
  if (w <= 0 || h <= 0) return 0;
  std::vector<int> box;
  int ox = 0, oy = 0;
  for (int tries = 0; ; ++tries) {
    if (at_origin) { ox = oy = 0; }
    else if (P.wrap) { ox = rng_.below(P.nc); oy = rng_.below(P.nr); }
    else {
      if (w > P.nc || h > P.nr) return 0;
      ox = rng_.below(P.nc - w + 1); oy = rng_.below(P.nr - h + 1);
    }
    if (visit_stamp_ == INT_MAX) { std::fill(visit_.begin(), visit_.end(), 0); visit_stamp_ = 0; }
    const int stamp = ++visit_stamp_;
    box.clear();
    int c;
    for (int i = 0; i < w; ++i)
      for (int j = 0; j < h; ++j)
        if (P.map(ox + i, oy + j, c) && visit_[c] != stamp && P.avail(c)) {
          visit_[c] = stamp; box.push_back(c);
        }
    const bool ok = static_cast<long long>(box.size()) >= size;
    if (!ok && !at_origin && tries + 1 < P_.max_tries) continue;
    for (int cc : box) P.take(cc, id, cells);
    long long n = static_cast<long long>(box.size());
    if (!ok) return n;  // could not find room: keep the last attempt (shortfall)
    int step = 2;
    const int smaxh = std::max(w, h) + 1;
    while (n > size) {
      const int cx = rng_.below(w), cy = rng_.below(h);
      const long long cir = 1LL * step * step + 1;
      for (int ix = cx - step; ix <= cx + step && n > size; ++ix)
        for (int iy = cy - step; iy <= cy + step && n > size; ++iy) {
          const long long d2 = 1LL * (ix - cx) * (ix - cx) + 1LL * (iy - cy) * (iy - cy);
          if (d2 >= cir) continue;
          if (P.map(ox + pmod(ix, w), oy + pmod(iy, h), c) && (*P.occ)[c] == id) {
            P.release(c); --n;
          }
        }
      if (step < smaxh) ++step;
    }
    const std::vector<int>& occ = *P.occ;
    cells.erase(std::remove_if(cells.begin(), cells.end(),
                               [&](int cc) { return occ[cc] != id; }),
                cells.end());
    return n;
  }
}

// RELOCATE: stamp a shape; re-place the parts that do not fit ------------------
void Simulator::stamp_relocate(const Shape& S, int id, bool orient) {
  const int nc = L_.ncol, nr = L_.nrow;
  std::vector<int> rx(S.dx), ry(S.dy), kx, ky;
  int tries = 0;
  while (!rx.empty() && navail_ > 0) {
    const int o = orient ? rng_.below(8) : 0;
    const int W = (o < 4) ? S.w : S.h, H = (o < 4) ? S.h : S.w;
    const int ox = rng_.below(nc + W - 1) - (W - 1);
    const int oy = rng_.below(nr + H - 1) - (H - 1);
    kx.clear(); ky.clear();
    for (size_t k = 0; k < rx.size(); ++k) {
      int u, v;
      orient_cell(o, rx[k], ry[k], S.w, S.h, u, v);
      const int x = ox + u, y = oy + v;
      bool done = false;
      if (x >= 0 && y >= 0 && x < nc && y < nr) {
        const int c = x + y * nc;
        if (L_.cls[c] >= 0 && burned_[c] == 0) {
          burned_[c] = id; --navail_; ++placed_; done = true;
        }
      }
      if (!done) { kx.push_back(rx[k]); ky.push_back(ry[k]); }
    }
    rx.swap(kx); ry.swap(ky);
    if (!rx.empty() && ++tries >= P_.max_tries) break;
  }
}

// SHIFT (CLIP / TORUS): move and turn an observed fire as a whole ------------------
void Simulator::shift_fire(const Shape& S, int id) {
  const int nc = L_.ncol, nr = L_.nrow;
  Plane P{nc, nr, bnd_ == TORUS, &L_.cls, &burned_, &navail_};
  std::vector<int> cs, dummy;
  for (int tries = 0; ; ++tries) {
    const int o = rng_.below(8);
    const int W = (o < 4) ? S.w : S.h, H = (o < 4) ? S.h : S.w;
    bool possible = true;
    int ox = 0, oy = 0;
    if (bnd_ == CLIP) {
      if (W > nc || H > nr) possible = false;
      else { ox = rng_.below(nc - W + 1); oy = rng_.below(nr - H + 1); }
    } else { ox = rng_.below(nc); oy = rng_.below(nr); }
    if (visit_stamp_ == INT_MAX) { std::fill(visit_.begin(), visit_.end(), 0); visit_stamp_ = 0; }
    const int stamp = ++visit_stamp_;
    cs.clear();
    bool ok = possible;
    if (possible) {
      for (int k = 0; k < S.size(); ++k) {
        int u, v, c;
        orient_cell(o, S.dx[k], S.dy[k], S.w, S.h, u, v);
        if (P.map(ox + u, oy + v, c) && visit_[c] != stamp && P.avail(c)) {
          visit_[c] = stamp; cs.push_back(c);
        } else ok = false;
      }
    }
    if (ok || tries + 1 >= P_.max_tries) {
      // as in the original, after max_tries the cells that fit are kept
      for (int c : cs) { P.take(c, id, dummy); ++placed_; }
      dummy.clear();
      return;
    }
  }
}

// RANDOM POINTS: burned cells scattered at random --------------------------------
void Simulator::random_points() {
  static thread_local std::vector<int> av;
  av.clear();
  for (size_t c = 0; c < burned_.size(); ++c)
    if (L_.cls[c] >= 0) av.push_back(static_cast<int>(c));
  size_t idx = 0;
  for (size_t f = 0; f < shapes_.size(); ++f) {
    const int size = shapes_[f].size();
    for (int k = 0; k < size && idx < av.size(); ++k) {
      const size_t j = idx + rng_.below(static_cast<int>(av.size() - idx));
      std::swap(av[idx], av[j]);
      burned_[av[idx]] = static_cast<int>(f) + 1;
      ++idx; --navail_; ++placed_;
    }
  }
}

// One generated fire (all methods except shift and random points) -------------------
void Simulator::generate_one(Method m, int size, int id, const Shape* S) {
  if (size <= 0) return;
  std::vector<int> cells;
  const int nc = L_.ncol, nr = L_.nrow;
  if (bnd_ != RELOCATE) {
    Plane P{nc, nr, bnd_ == TORUS, &L_.cls, &burned_, &navail_};
    long long n = 0;
    if (m == FRACTAL_HOLES) {
      n = fractal_holes(P, *S, size, id, cells, false);
    } else {
      const int c = random_available_cell();
      if (c < 0) return;
      const int x0 = c % nc, y0 = c / nc;
      switch (m) {
      case ONE_BLOCK: case BLOCKS:   n = grow_block(P, x0, y0, size, id, cells); break;
      case ONE_CIRCLE: case CIRCLES: n = grow_disc(P, x0, y0, size, id, cells, 0); break;
      case SCOTT_GRADIENT:           n = grow_disc(P, x0, y0, size, id, cells, 1); break;
      case SCOTT_UNIFORM:            n = grow_disc(P, x0, y0, size, id, cells, 2); break;
      case ONE_WALK: case WALKS:     n = walk(P, x0, y0, size, id, cells); break;
      default:                       n = clustered_walk(P, x0, y0, size, id, cells); break;
      }
    }
    placed_ += n;
    return;
  }
  // RELOCATE: build the shape in an empty template, then stamp it
  Plane T{nc, nr, false, nullptr, &tmpl_, nullptr};
  if (m == FRACTAL_HOLES) {
    fractal_holes(T, *S, size, id, cells, true);
  } else {
    const int x0 = rng_.below(std::max(1, nc / 2)) + nc / 4;
    const int y0 = rng_.below(std::max(1, nr / 2)) + nr / 4;
    switch (m) {
    case ONE_BLOCK: case BLOCKS:   grow_block(T, x0, y0, size, id, cells); break;
    case ONE_CIRCLE: case CIRCLES: grow_disc(T, x0, y0, size, id, cells, 0); break;
    case SCOTT_GRADIENT:           grow_disc(T, x0, y0, size, id, cells, 1); break;
    case SCOTT_UNIFORM:            grow_disc(T, x0, y0, size, id, cells, 2); break;
    case ONE_WALK: case WALKS:     walk(T, x0, y0, size, id, cells); break;
    default:                       clustered_walk(T, x0, y0, size, id, cells); break;
    }
  }
  if (cells.empty()) return;
  Shape G;
  int xmin = INT_MAX, ymin = INT_MAX, xmax = -1, ymax = -1;
  for (int c : cells) {
    const int x = c % nc, y = c / nc;
    xmin = std::min(xmin, x); xmax = std::max(xmax, x);
    ymin = std::min(ymin, y); ymax = std::max(ymax, y);
  }
  G.w = xmax - xmin + 1; G.h = ymax - ymin + 1;
  for (int c : cells) {
    G.dx.push_back(c % nc - xmin); G.dy.push_back(c / nc - ymin);
    tmpl_[c] = 0;
  }
  stamp_relocate(G, id, false);
}

void Simulator::run(Method m) {
  std::fill(burned_.begin(), burned_.end(), 0);
  navail_ = L_.nvalid;
  placed_ = 0;
  long long total = 0;
  for (const Shape& S : shapes_) total += S.size();
  requested_ = total;
  const int nf = static_cast<int>(shapes_.size());

  switch (m) {
  case RANDOM_POINTS:
    random_points();
    return;
  case SHIFT:
    for (int f = 0; f < nf; ++f) {
      if (shapes_[f].size() == 0) continue;
      if (bnd_ == RELOCATE) stamp_relocate(shapes_[f], f + 1, true);
      else shift_fire(shapes_[f], f + 1);
    }
    return;
  case ONE_BLOCK: case ONE_CIRCLE: case ONE_WALK: case ONE_CLUSTERED_WALK: {
    const int size = total > INT_MAX ? INT_MAX : static_cast<int>(total);
    generate_one(m, size, 1, nullptr);
    return;
  }
  default:
    for (int f = 0; f < nf; ++f)
      generate_one(m, shapes_[f].size(), f + 1, &shapes_[f]);
    return;
  }
}

} // namespace firesel
