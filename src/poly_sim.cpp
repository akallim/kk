#include "poly_sim.h"
#include <algorithm>
#include <climits>
#include <cmath>

namespace fv {

static const double PI = 3.14159265358979323846;

// --- shapes ------------------------------------------------------------------
Shape shape_from_segs(const std::vector<Seg>& s, double area) {
  Shape S; S.area = area;
  if (s.empty()) return S;
  double x0 = s[0].x1, x1 = x0, y0 = s[0].y1, y1 = y0;
  for (const Seg& e : s) {
    x0 = std::min(x0, std::min(e.x1, e.x2)); x1 = std::max(x1, std::max(e.x1, e.x2));
    y0 = std::min(y0, std::min(e.y1, e.y2)); y1 = std::max(y1, std::max(e.y1, e.y2));
  }
  S.w = x1 - x0; S.h = y1 - y0;
  S.segs.reserve(s.size());
  for (const Seg& e : s) S.segs.push_back({e.x1 - x0, e.y1 - y0, e.x2 - x0, e.y2 - y0});
  return S;
}

static std::vector<Seg> moved(const std::vector<Seg>& s, double dx, double dy) {
  std::vector<Seg> r(s);
  for (Seg& e : r) { e.x1 += dx; e.x2 += dx; e.y1 += dy; e.y2 += dy; }
  return r;
}
static std::vector<Seg> rect(double x0, double y0, double x1, double y1) {
  return {{x0, y0, x1, y0}, {x1, y0, x1, y1}, {x1, y1, x0, y1}, {x0, y1, x0, y0}};
}
// regular polygon with the same area as the circle of radius r
static std::vector<Seg> circle(double cx, double cy, double r, int n = 64) {
  const double R = r * std::sqrt(2 * PI / (n * std::sin(2 * PI / n)));
  std::vector<double> x(n), y(n);
  for (int i = 0; i < n; ++i) { x[i] = cx + R * std::cos(2 * PI * (i + 0.5) / n); y[i] = cy + R * std::sin(2 * PI * (i + 0.5) / n); }
  std::vector<Seg> s;
  for (int i = 0; i < n; ++i) { const int j = (i + 1) % n; s.push_back({x[i], y[i], x[j], y[j]}); }
  return s;
}
// Outline of a set of touching trapezoids: seams between neighbours cancel, so
// shapes do not become more and more fragmented when they are cut repeatedly.
static std::vector<Seg> trap_segs(const std::vector<Trap>& tr) {
  typedef std::pair<double, double> DD;    // (fixed coordinate, end of an interval)
  std::vector<Seg> s;
  std::vector<DD> ver, hor;
  s.reserve(2 * tr.size());
  auto edge = [&](double x1, double y1, double x2, double y2) {
    if (y1 == y2) { hor.emplace_back(y1, x1); hor.emplace_back(y1, x2); }
    else s.push_back({x1, y1, x2, y2});
  };
  for (const Trap& t : tr) {
    edge(t.x1, t.b1, t.x2, t.b2); edge(t.x1, t.t1, t.x2, t.t2);
    ver.emplace_back(t.x1, t.b1); ver.emplace_back(t.x1, t.t1);
    ver.emplace_back(t.x2, t.b2); ver.emplace_back(t.x2, t.t2);
  }
  auto merge = [&](std::vector<DD>& v, bool vertical) {
    std::sort(v.begin(), v.end());
    size_t n = 0;
    for (size_t i = 0; i < v.size(); ++i) { if (n > 0 && v[n - 1] == v[i]) --n; else v[n++] = v[i]; }
    for (size_t i = 0; i + 1 < n; i += 2) {
      if (vertical) s.push_back({v[i].first, v[i].second, v[i].first, v[i + 1].second});
      else s.push_back({v[i].second, v[i].first, v[i + 1].second, v[i].first});
    }
  };
  merge(ver, true); merge(hor, false);
  return s;
}
static double traps_area(const std::vector<Trap>& tr) { double a = 0; for (const Trap& t : tr) a += trap_area(t); return a; }

struct Box { double x0, y0, x1, y1; };
static Box bbox(const std::vector<Seg>& s) {
  Box b{1e300, 1e300, -1e300, -1e300};
  for (const Seg& e : s) {
    b.x0 = std::min(b.x0, std::min(e.x1, e.x2)); b.x1 = std::max(b.x1, std::max(e.x1, e.x2));
    b.y0 = std::min(b.y0, std::min(e.y1, e.y2)); b.y1 = std::max(b.y1, std::max(e.y1, e.y2));
  }
  return b;
}

// --- geometric models ----------------------------------------------------------
void GeoSim::commit(const std::vector<Trap>& tr, int id) {
  E_.burn(tr);
  if (keep_) for (const Trap& t : tr) keep_->push_back({id, t});
}

// The shape itself or, on the torus, all its copies that touch the rectangle
std::vector<Layer> GeoSim::layers(const std::vector<Seg>& s) const {
  std::vector<Layer> L;
  if (bnd_ != TORUS) { L.resize(1); L[0].segs = s; return L; }
  const Box b = bbox(s);
  for (int i = -2; i <= 2; ++i) for (int j = -2; j <= 2; ++j) {
    const double dx = i * E_.G.w, dy = j * E_.G.h;
    if (b.x0 + dx >= E_.G.w || b.x1 + dx <= 0 || b.y0 + dy >= E_.G.h || b.y1 + dy <= 0) continue;
    Layer l; l.segs = moved(s, dx, dy); l.group = static_cast<int>(L.size());
    L.push_back(l);
  }
  return L;
}

// Random orthogonal matrix (a b; c d)
void GeoSim::orientation(double& a, double& b, double& c, double& d) {
  double ca = 1, sa = 0;
  if (P_.rotation == 0) { const double t = 2 * PI * rng_.unif(); ca = std::cos(t); sa = std::sin(t); }
  else if (P_.rotation == 1) { const int q = rng_.below(4); ca = q == 0 ? 1 : q == 2 ? -1 : 0; sa = q == 1 ? 1 : q == 3 ? -1 : 0; }
  const double f = (P_.reflect && rng_.unif() < 0.5) ? -1 : 1;
  a = f * ca; b = -sa; c = f * sa; d = ca;
}

Shape GeoSim::orient(const Shape& S) {
  double a, b, c, d;
  orientation(a, b, c, d);
  std::vector<Seg> s(S.segs);
  auto tr = [&](double& x, double& y) { const double u = a * x + b * y; y = c * x + d * y; x = u; };
  for (Seg& e : s) { tr(e.x1, e.y1); tr(e.x2, e.y2); }
  return shape_from_segs(s, S.area);
}

// Square or disc around a random unburned point, enlarged until it contains
// the area A of unburned study area.
void GeoSim::grow(bool disc, double A, int id) {
  const double W = E_.G.w, H = E_.G.h;
  A = std::min(A, E_.left);
  if (A <= 0) return;
  double x = 0, y = 0;
  bool ok = false;
  for (int t = 0; t < 1000000 && !ok; ++t) {
    x = rng_.unif() * W; y = rng_.unif() * H;
    ok = E_.class_at(x, y) >= 0 && !E_.burned_at(x, y);
  }
  if (!ok) return;
  auto shape = [&](double s) { return layers(disc ? circle(x, y, s) : rect(x - s, y - s, x + s, y + s)); };
  const double smax = 2 * (W + H);
  double s = disc ? std::sqrt(A / PI) : std::sqrt(A) / 2, lo = 0, alo = 0, hi = -1, ahi = 0;
  for (int it = 0; it < 100; ++it) {
    const double a = E_.eval(shape(s), nullptr, nullptr);
    if (std::fabs(a - A) <= 1e-7 * A) break;
    if (a < A) { lo = s; alo = a; if (s >= smax) break; } else { hi = s; ahi = a; }
    if (hi < 0) s = std::min(smax, s * (a > 0 ? std::min(2.0, std::max(1.02, 1.01 * std::sqrt(A / a))) : 2.0));
    else {
      // interpolate on s^2 (area grows roughly with s^2); bisect now and then
      double z = (it % 4 == 3) ? 0.5 : (A - alo) / (ahi - alo);
      z = std::min(0.99, std::max(0.01, z));
      s = std::sqrt(lo * lo + z * (hi * hi - lo * lo));
      if (hi - lo <= 1e-12 * hi) break;
    }
  }
  tr_.clear();
  placed += E_.eval(shape(s), area_, &tr_);
  commit(tr_, id);
}

// An observed fire moved (and turned) as a whole
void GeoSim::shift(const Shape& S0, int id) {
  const double W = E_.G.w, H = E_.G.h, tol = P_.fit_tolerance * S0.area;
  for (int tries = 1; ; ++tries) {
    const bool last = tries >= P_.max_tries;
    const Shape S = orient(S0);
    double ox, oy;
    if (bnd_ == TORUS) { ox = rng_.unif() * W; oy = rng_.unif() * H; }
    else {
      if (S.w > W || S.h > H) { if (last) return; continue; }
      ox = rng_.unif() * (W - S.w); oy = rng_.unif() * (H - S.h);
    }
    if (!last) {
      // quick rejection: some vertices on unavailable ground
      const size_t n = S.segs.size(), step = std::max<size_t>(1, n / 16);
      int bad = 0;
      for (size_t i = 0; i < n && bad < 2; i += step) {
        double x = ox + S.segs[i].x1, y = oy + S.segs[i].y1;
        // a hair inside the bounding box centre, so that touching edges pass
        x += (ox + S.w / 2 - x) * 1e-6; y += (oy + S.h / 2 - y) * 1e-6;
        if (bnd_ == TORUS) { x = std::fmod(x, W); y = std::fmod(y, H); }
        if (E_.class_at(x, y) < 0 || E_.burned_at(x, y)) ++bad;
      }
      if (bad >= 2 && P_.fit_tolerance < 0.05) continue;
    }
    const std::vector<Layer> L = layers(moved(S.segs, ox, oy));
    double miss = 0;
    tr_.clear();
    std::vector<double> a(E_.K, 0.0);
    const double got = E_.eval(L, a.data(), &tr_, &miss, last ? -1 : tol);
    if (last || miss <= tol) {
      // after max_tries the part that fits is kept, as in the original
      if (area_) for (int k = 0; k < E_.K; ++k) area_[k] += a[k];
      placed += got;
      commit(tr_, id);
      return;
    }
  }
}

// Cuts circular holes of growing size until 'target' is left. Holes wrap
// around inside the fire's bounding box.
void GeoSim::cut_holes(Engine& E, std::vector<Trap>& rem, double ox, double oy, double w, double h,
                       double target, bool torus) {
  double a = traps_area(rem);
  double r = 2 * P_.grain;
  const double rmax = std::max(w, h);
  for (int it = 0; it < 100000 && a > target * (1 + 1e-7); ++it) {
    const double cx = rng_.unif() * w, cy = rng_.unif() * h;
    const std::vector<Seg> pos = trap_segs(rem);
    auto build = [&](double rad) {
      std::vector<Layer> L(1);
      L[0].segs = pos;
      const int m = torus ? 1 : 0;
      for (int ti = -m; ti <= m; ++ti) for (int tj = -m; tj <= m; ++tj) {
        const double bx = ox + ti * E.G.w, by = oy + tj * E.G.h;
        if (bx >= E.G.w || by >= E.G.h || bx + w <= 0 || by + h <= 0) continue;
        for (int i = -1; i <= 1; ++i) for (int j = -1; j <= 1; ++j) {
          const double x = cx + i * w, y = cy + j * h;
          if (x + rad * 1.01 <= 0 || x - rad * 1.01 >= w || y + rad * 1.01 <= 0 || y - rad * 1.01 >= h) continue;
          Layer l; l.neg = true; l.segs = circle(bx + x, by + y, rad, 48);
          L.push_back(l);
        }
      }
      return L;
    };
    double rad = std::min(r, rmax);
    double left = E.eval(build(rad), nullptr, nullptr);
    if (left < target) {                    // last hole: find the radius that fits
      double lo = 0, hi = rad;
      for (int b = 0; b < 40 && std::fabs(left - target) > 1e-7 * target; ++b) {
        rad = 0.5 * (lo + hi);
        left = E.eval(build(rad), nullptr, nullptr);
        if (left < target) hi = rad; else lo = rad;
      }
    }
    std::vector<Trap> nx;
    a = E.eval(build(rad), nullptr, &nx);
    rem.swap(nx);
    if (r < rmax) r += P_.grain;
  }
}

static Engine scratch_engine(double w, double h, size_t nseg) {
  int n = static_cast<int>(std::sqrt(nseg / 4.0));
  n = std::max(1, std::min(64, n));
  return Engine(Grid(w, h, n, n));
}

// FRACTAL HOLES: the fire's bounding box with holes
void GeoSim::holes(const Shape& S, int id) {
  const double W = E_.G.w, H = E_.G.h;
  if (bnd_ == RELOCATE) {
    Engine E = scratch_engine(S.w, S.h, 400);
    std::vector<Trap> rem;
    std::vector<Layer> L(1); L[0].segs = rect(0, 0, S.w, S.h);
    E.eval(L, nullptr, &rem);
    cut_holes(E, rem, 0, 0, S.w, S.h, S.area, false);
    relocate(shape_from_segs(trap_segs(rem), S.area), id, false);
    return;
  }
  if (bnd_ == CLIP && (S.w > W || S.h > H)) return;
  for (int tries = 1; ; ++tries) {
    const double ox = rng_.unif() * (bnd_ == TORUS ? W : W - S.w);
    const double oy = rng_.unif() * (bnd_ == TORUS ? H : H - S.h);
    tr_.clear();
    const double got = E_.eval(layers(rect(ox, oy, ox + S.w, oy + S.h)), nullptr, &tr_);
    if (got < S.area * (1 - P_.fit_tolerance) && tries < P_.max_tries) continue;
    cut_holes(E_, tr_, ox, oy, S.w, S.h, S.area, bnd_ == TORUS);
    std::vector<Layer> L(1); L[0].segs = trap_segs(tr_);
    placed += E_.eval(L, area_, nullptr);
    commit(tr_, id);
    return;
  }
}

// Rotation (or reflection) followed by a shift
struct Move {
  double a = 1, b = 0, c = 0, d = 1, tx = 0, ty = 0;
  std::vector<Seg> operator()(std::vector<Seg> s) const {
    auto f = [&](double& x, double& y) { const double u = a * x + b * y + tx; y = c * x + d * y + ty; x = u; };
    for (Seg& e : s) { f(e.x1, e.y1); f(e.x2, e.y2); }
    return s;
  }
  Move inverse() const {                   // the matrix is orthogonal
    Move m; m.a = a; m.b = c; m.c = b; m.d = d;
    m.tx = -(a * tx + c * ty); m.ty = -(b * tx + d * ty);
    return m;
  }
};

// RELOCATE: stamp a shape; what does not fit is stamped again elsewhere. The
// remainder is kept as the original shape minus everything already placed.
void GeoSim::relocate(const Shape& S, int id, bool turn) {
  const double W = E_.G.w, H = E_.G.h, tol = P_.fit_tolerance * S.area, tiny = 1e-8 * S.area;
  double remaining = S.area;
  std::vector<Layer> home(2), L(2);        // the shape; the parts already placed
  home[0].segs = S.segs; L[1].neg = true;
  for (int tries = 0; tries < P_.max_tries && remaining > tol && E_.left > 0; ++tries) {
    Move M;
    if (turn) orientation(M.a, M.b, M.c, M.d);
    const Box b = bbox(M(S.segs));
    M.tx = rng_.unif() * (W + b.x1 - b.x0) - b.x1;
    M.ty = rng_.unif() * (H + b.y1 - b.y0) - b.y1;
    L[0].segs = M(home[0].segs); L[1].segs = M(home[1].segs);
    tr_.clear();
    const double got = E_.eval(L, area_, &tr_);
    placed += got; remaining -= got;
    tr_.erase(std::remove_if(tr_.begin(), tr_.end(), [&](const Trap& t) { return trap_area(t) < tiny; }), tr_.end());
    if (tr_.empty()) continue;
    commit(tr_, id);
    if (remaining <= tol) break;
    const std::vector<Seg> back = M.inverse()(trap_segs(tr_));
    home[1].segs.insert(home[1].segs.end(), back.begin(), back.end());
  }
}

void GeoSim::run(int m, double* area, std::vector<Piece>* keep) {
  E_.reset();
  area_ = area; keep_ = keep;
  placed = 0; requested = 0;
  for (const Shape& s : F_) requested += s.area;
  const bool disc = m == ONE_CIRCLE || m == CIRCLES;
  auto compact = [&](double A, int id) {
    if (bnd_ == RELOCATE) {
      const double r = std::sqrt(A / PI), s = std::sqrt(A);
      relocate(shape_from_segs(disc ? circle(0, 0, r) : rect(0, 0, s, s), A), id, false);
    } else grow(disc, A, id);
  };
  if (m == ONE_BLOCK || m == ONE_CIRCLE) { compact(requested, 1); return; }
  for (size_t f = 0; f < F_.size(); ++f) {
    const int id = static_cast<int>(f) + 1;
    if (m == SHIFT) { if (bnd_ == RELOCATE) relocate(F_[f], id, true); else shift(F_[f], id); }
    else if (m == FRACTAL_HOLES) holes(F_[f], id);
    else compact(F_[f].area, id);
  }
}

// --- grain models ----------------------------------------------------------------
struct GrainSim::Plane {
  GrainSim& S;
  bool wrap, land;              // land = false: empty template, every grain is whole
  std::vector<double>& occ;
  std::vector<CellUse>& cells;
  int id;
  double need;                  // area still to burn
  double eps;
  bool map(int x, int y, int& c) const {
    if (wrap) { x %= S.nc_; if (x < 0) x += S.nc_; y %= S.nr_; if (y < 0) y += S.nr_; }
    else if (x < 0 || y < 0 || x >= S.nc_ || y >= S.nr_) return false;
    c = x + y * S.nc_;
    return true;
  }
  bool valid(int c) const { return !land || S.tot_[c] > 0; }
  bool avail(int c) const { return valid(c) && occ[c] == 0; }
  bool done() const { return need <= eps; }
  void take(int c) {
    const double a = land ? S.tot_[c] : S.full_;
    const double f = std::min(1.0, need / a);
    occ[c] = f; need -= f * a;
    cells.push_back({c, id, f});
    if (land) { S.left_ -= a; --S.nfree_; S.placed += f * a; }
  }
};

GrainSim::GrainSim(int nc, int nr, double full, const std::vector<double>& tot,
                   const std::vector<double>& fire_area, int boundary, const Params& P, Rng& rng)
  : nc_(nc), nr_(nr), full_(full), tot_(tot), A_(fire_area), bnd_(boundary), P_(P), rng_(rng) {
  occ_.assign(tot.size(), 0); visit_.assign(tot.size(), 0);
  if (boundary == RELOCATE) tmpl_.assign(tot.size(), 0);
  for (double a : tot) if (a > 0) { ++nvalid_; total_ += a; }
}

// Uniform over the unburned study area
int GrainSim::seed() {
  if (nfree_ <= 0) return -1;
  for (int t = 0; t < 200000; ++t) {
    const int c = rng_.below(nc_) + rng_.below(nr_) * nc_;
    if (tot_[c] > 0 && occ_[c] == 0 && rng_.unif() * full_ < tot_[c]) return c;
  }
  std::vector<int> f;
  for (size_t c = 0; c < occ_.size(); ++c) if (tot_[c] > 0 && occ_[c] == 0) f.push_back(static_cast<int>(c));
  return f.empty() ? -1 : f[rng_.below(static_cast<int>(f.size()))];
}

bool GrainSim::jump(Plane& P, int& x, int& y) {
  if (P.land && nfree_ <= 0) return false;
  int c;
  const int rmax = std::max(nc_, nr_) + 1;
  for (int r = 1; r <= rmax; ++r)
    for (int ix = x + r; ix >= x - r + 1; --ix) {
      const bool edge = ix == x + r || ix == x - r + 1;
      for (int iy = y + r; iy >= y - r + 1; iy -= edge ? 1 : std::max(1, 2 * r - 1))
        if (P.map(ix, iy, c) && P.avail(c)) { x = c % nc_; y = c / nc_; return true; }
    }
  return false;
}

// Scott clusters: disc grown band by band, each grain burns with a probability
void GrainSim::disc(Plane& P, int x0, int y0, double, int scott) {
  int c;
  if (!P.map(x0, y0, c) || !P.avail(c)) return;
  if (stamp_ == INT_MAX) { std::fill(visit_.begin(), visit_.end(), 0); stamp_ = 0; }
  const int stamp = ++stamp_;
  visit_[c] = stamp;
  P.take(c);
  double density = scott == 2 ? P_.scott_density : 1.0;
  const int smax = nc_ + nr_ + 2;
  for (int s = 1; !P.done() && s <= smax; ++s) {
    for (int dx = -s; dx <= s - 1 && !P.done(); ++dx) {
      const int b = static_cast<int>(std::floor(std::sqrt(static_cast<double>(1LL * s * s - 1LL * dx * dx))));
      const int lo = std::max(-s, -b), hi = std::min(s - 1, b);
      int elo = 1, ehi = 0;                 // covered at step s-1
      if (s >= 2 && dx >= -(s - 1) && dx <= s - 2) {
        const int b2 = static_cast<int>(std::floor(std::sqrt(static_cast<double>(1LL * (s - 1) * (s - 1) - 1LL * dx * dx))));
        elo = std::max(-(s - 1), -b2); ehi = std::min(s - 2, b2);
      }
      for (int dy = lo; dy <= hi && !P.done(); ++dy) {
        if (dy >= elo && dy <= ehi) { dy = ehi; continue; }
        if (!P.map(x0 + dx, y0 + dy, c) || visit_[c] == stamp) continue;
        visit_[c] = stamp;
        if (rng_.unif() < density && P.avail(c)) P.take(c);
      }
    }
    if (scott == 1) {
      if (density > P_.scott_min_density) { if (s + 1 > 4) density -= 0.01; }
      else density = P_.scott_min_density;
    }
  }
}

void GrainSim::walk(Plane& P, int x, int y, double) {
  int c;
  if (!P.map(x, y, c) || !P.avail(c)) return;
  P.take(c);
  long long stuck = 0, idle = 0;
  while (!P.done()) {
    const int dx = static_cast<int>(rng_.unif() * 4.0 - 2.0), dy = static_cast<int>(rng_.unif() * 4.0 - 2.0);
    if (P.map(x + dx, y + dy, c)) {
      if (P.valid(c)) {
        if (P.avail(c)) { P.take(c); stuck = 0; idle = 0; } else ++idle;
        x = c % nc_; y = c / nc_;
      } else { ++stuck; ++idle; }
    } else ++idle;
    if (!P.done() && (stuck > P_.walk_stuck || idle > P_.max_idle_steps)) {
      if (!jump(P, x, y)) break;
      idle = 0;
    }
  }
}

void GrainSim::clustered(Plane& P, int x, int y, double) {
  int c;
  if (!P.map(x, y, c) || !P.avail(c)) return;
  P.take(c);
  long long stuck = 0, idle = 0;
  while (!P.done()) {
    double w[9], total = 0;
    for (int q = 0; q < 9; ++q) {
      const int i = q / 3 - 1, j = q % 3 - 1;
      w[q] = 0;
      if (q == 4) continue;
      double cnt = 1 + P_.clustered_walk_k;
      for (int ii = -1; ii <= 1; ++ii) for (int jj = -1; jj <= 1; ++jj)
        if (P.map(x + i + ii, y + j + jj, c) && P.occ[c] > 0) cnt += 1;
      w[q] = cnt; total += cnt;
    }
    const double r = rng_.unif() * total;
    double cum = 0;
    int pick = 8;
    for (int q = 0; q < 9; ++q) { cum += w[q]; if (w[q] > 0 && r < cum) { pick = q; break; } }
    if (P.map(x + pick / 3 - 1, y + pick % 3 - 1, c)) {
      if (P.valid(c)) {
        if (P.avail(c)) { P.take(c); stuck = 0; idle = 0; } else ++idle;
        x = c % nc_; y = c / nc_;
      } else { ++stuck; ++idle; }
    } else ++idle;
    if (!P.done() && (stuck > P_.clustered_walk_stuck || idle > P_.max_idle_steps)) {
      if (!jump(P, x, y)) break;
      c = x + y * nc_;
      if (P.avail(c)) P.take(c);
      stuck = 0; idle = 0;
    }
  }
}

void GrainSim::random_points() {
  av_.clear();
  for (size_t c = 0; c < tot_.size(); ++c) if (tot_[c] > 0) av_.push_back(static_cast<int>(c));
  size_t i = 0;
  for (size_t f = 0; f < A_.size(); ++f) {
    Plane P{*this, false, true, occ_, used_, static_cast<int>(f) + 1, A_[f], 1e-9 * A_[f]};
    while (!P.done() && i < av_.size()) {
      std::swap(av_[i], av_[i + rng_.below(static_cast<int>(av_.size() - i))]);
      P.take(av_[i++]);
    }
  }
}

// Stamps grains at random positions; the part of a grain outside the study
// area, and grains on occupied ground, are stamped again
void GrainSim::relocate(const std::vector<CellUse>& cells, double A, int id) {
  std::vector<CellUse> rem(cells), nx;
  int x0 = INT_MAX, y0 = INT_MAX, x1 = -1, y1 = -1;
  for (const CellUse& u : rem) {
    x0 = std::min(x0, u.cell % nc_); x1 = std::max(x1, u.cell % nc_);
    y0 = std::min(y0, u.cell / nc_); y1 = std::max(y1, u.cell / nc_);
  }
  const int w = x1 - x0 + 1, h = y1 - y0 + 1;
  double need = A;
  for (int tries = 0; tries < P_.max_tries && need > P_.fit_tolerance * A && nfree_ > 0; ++tries) {
    const int ox = rng_.below(nc_ + w - 1) - (w - 1), oy = rng_.below(nr_ + h - 1) - (h - 1);
    nx.clear();
    for (const CellUse& u : rem) {
      const int x = ox + u.cell % nc_ - x0, y = oy + u.cell / nc_ - y0;
      const int c = x + y * nc_;
      if (x < 0 || y < 0 || x >= nc_ || y >= nr_ || tot_[c] <= 0 || occ_[c] > 0) { nx.push_back(u); continue; }
      const double a = u.frac * tot_[c];
      occ_[c] = u.frac; used_.push_back({c, id, u.frac});
      left_ -= tot_[c]; --nfree_; placed += a; need -= a;
      const double rest = u.frac * (1 - tot_[c] / full_);
      if (rest > 1e-9) nx.push_back({u.cell, u.id, rest});
    }
    rem.swap(nx);
    if (rem.empty()) break;
  }
}

void GrainSim::one(int m, double A, int id) {
  auto draw = [&](Plane& P, int x, int y) {
    if (m == SCOTT_GRADIENT) disc(P, x, y, A, 1);
    else if (m == SCOTT_UNIFORM) disc(P, x, y, A, 2);
    else if (m == ONE_WALK || m == WALKS) walk(P, x, y, A);
    else clustered(P, x, y, A);
  };
  if (bnd_ != RELOCATE) {
    const int c = seed();
    if (c < 0) return;
    Plane P{*this, bnd_ == TORUS, true, occ_, used_, id, A, 1e-9 * A};
    draw(P, c % nc_, c / nc_);
    return;
  }
  std::vector<CellUse> cells;
  Plane P{*this, false, false, tmpl_, cells, id, A, 1e-9 * A};
  draw(P, rng_.below(std::max(1, nc_ / 2)) + nc_ / 4, rng_.below(std::max(1, nr_ / 2)) + nr_ / 4);
  for (const CellUse& u : cells) tmpl_[u.cell] = 0;
  if (!cells.empty()) relocate(cells, A, id);
}

void GrainSim::run(int m) {
  for (const CellUse& u : used_) occ_[u.cell] = 0;
  used_.clear();
  left_ = total_; nfree_ = nvalid_; placed = 0; requested = 0;
  for (double a : A_) requested += a;
  if (m == RANDOM_POINTS) { random_points(); return; }
  if (m == ONE_WALK || m == ONE_CLUSTERED_WALK) { one(m, requested, 1); return; }
  for (size_t f = 0; f < A_.size(); ++f) one(m, A_[f], static_cast<int>(f) + 1);
}

} // namespace fv
