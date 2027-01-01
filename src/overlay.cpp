#include "overlay.h"
#include <algorithm>
#include <cmath>

namespace fv {

int Grid::col(double x) const {
  int c = static_cast<int>(std::floor(x / tw));
  c = std::max(0, std::min(nx - 1, c));
  while (c > 0 && x < xb(c)) --c;
  while (c < nx - 1 && x >= xb(c + 1)) ++c;
  return c;
}
// -1 = below the extent, ny = above it
int Grid::row(double y) const {
  if (y < 0) return -1;
  if (y >= h) return ny;
  int r = static_cast<int>(std::floor(y / th));
  r = std::max(0, std::min(ny - 1, r));
  while (r > 0 && y < yb(r)) --r;
  while (r < ny - 1 && y >= yb(r + 1)) ++r;
  return r;
}

static void cancel_pairs(std::vector<double>& v) {
  std::sort(v.begin(), v.end());
  size_t n = 0;
  for (size_t i = 0; i < v.size(); ++i) {
    if (n > 0 && v[n - 1] == v[i]) --n; else v[n++] = v[i];
  }
  v.resize(n);
}

// Cuts edges at tile borders. piece(tile, x1, y1, x2, y2) receives the cut
// edges; base(tile, x) the x positions where the parity along the lower side of
// the tile changes (edges further down in the same column).
template <class FP, class FB>
static void bin_edges(const Grid& G, const std::vector<Seg>& segs, FP piece, FB base) {
  struct CE { int c; double x1, y1, x2, y2; };
  static thread_local std::vector<CE> ce;
  ce.clear();
  for (const Seg& s : segs) {
    double x1 = s.x1, y1 = s.y1, x2 = s.x2, y2 = s.y2;
    if (x1 == x2) continue;
    if (x1 > x2) { std::swap(x1, x2); std::swap(y1, y2); }
    if (x2 <= 0 || x1 >= G.w) continue;
    const double m = (y2 - y1) / (x2 - x1);
    double xa = x1, ya = y1;
    if (xa < 0) { xa = 0; ya = y1 + m * (0 - x1); }
    const double xe = std::min(x2, G.w);
    const double ye = x2 > G.w ? y1 + m * (G.w - x1) : y2;
    for (int c = G.col(xa); xa < xe; ++c) {
      const double xr = G.xb(c + 1);
      if (c >= G.nx - 1 || xr >= xe) { ce.push_back({c, xa, ya, xe, ye}); break; }
      const double yr = y1 + m * (xr - x1);
      if (xr > xa) ce.push_back({c, xa, ya, xr, yr});
      xa = xr; ya = yr;
    }
  }
  std::sort(ce.begin(), ce.end(), [](const CE& a, const CE& b) { return a.c < b.c; });

  static thread_local std::vector<std::pair<int, double>> tg;
  static thread_local std::vector<double> carry;
  for (size_t i = 0; i < ce.size(); ) {
    const int c = ce[i].c;
    tg.clear();
    size_t j = i;
    for (; j < ce.size() && ce[j].c == c; ++j) {
      const CE& e = ce[j];
      const double m = (e.y2 - e.y1) / (e.x2 - e.x1);
      const int ra = G.row(e.y1), rb = G.row(e.y2);
      const int dir = rb >= ra ? 1 : -1;
      double xa = e.x1, ya = e.y1;
      for (int r = ra; ; r += dir) {
        double xb = e.x2, yb = e.y2;
        if (r != rb) {
          yb = dir > 0 ? G.yb(r + 1) : G.yb(r);
          xb = e.x1 + (yb - e.y1) / m;
          xb = std::min(std::max(xb, xa), e.x2);
        }
        if (xb > xa && r < G.ny) {
          tg.emplace_back(r, xa); tg.emplace_back(r, xb);
          if (r >= 0) piece(c + r * G.nx, xa, ya, xb, yb);
        }
        xa = xb; ya = yb;
        if (r == rb) break;
      }
    }
    std::sort(tg.begin(), tg.end());
    carry.clear();
    size_t k = 0;
    while (k < tg.size() && tg[k].first < 0) carry.push_back(tg[k++].second);
    cancel_pairs(carry);
    int r = carry.empty() ? (k < tg.size() ? tg[k].first : G.ny) : 0;
    while (r < G.ny) {
      for (double x : carry) base(c + r * G.nx, x);
      const size_t k0 = k;
      while (k < tg.size() && tg[k].first == r) carry.push_back(tg[k++].second);
      if (k > k0) cancel_pairs(carry);
      if (carry.empty()) { if (k >= tg.size()) break; r = tg[k].first; }
      else ++r;
    }
    i = j;
  }
}

Engine::Engine(const Grid& g, int K_, const std::vector<Seg>& segs, const std::vector<int>& layer)
  : G(g), K(K_) {
  lt_.resize(static_cast<size_t>(G.nx) * G.ny);
  std::vector<std::vector<Seg>> by(K);
  for (size_t i = 0; i < segs.size(); ++i) by[layer[i]].push_back(segs[i]);
  for (int k = 0; k < K; ++k)
    bin_edges(G, by[k],
              [&](int t, double x1, double y1, double x2, double y2) { lt_[t].pieces.push_back({x1, y1, x2, y2, k}); },
              [&](int t, double x) { lt_[t].base.emplace_back(k, x); });
  finish_tiles();
}

Engine::Engine(const Grid& g) : G(g), K(1) {
  lt_.resize(static_cast<size_t>(G.nx) * G.ny);
  for (int r = 0; r < G.ny; ++r) for (int c = 0; c < G.nx; ++c) {
    LTile& L = lt_[c + static_cast<size_t>(r) * G.nx];
    L.base.emplace_back(0, G.xb(c)); L.base.emplace_back(0, G.xb(c + 1));
  }
  finish_tiles();
}

void Engine::finish_tiles() {
  burned_.resize(lt_.size());
  slot_of_.assign(lt_.size(), -1);
  TileContent full;
  std::vector<double> a(K);
  for (size_t t = 0; t < lt_.size(); ++t) {
    LTile& L = lt_[t];
    if (L.pieces.empty() && L.base.empty()) continue;
    const int c = static_cast<int>(t % G.nx);
    full.base.clear();
    full.base.emplace_back(0, G.xb(c)); full.base.emplace_back(0, G.xb(c + 1));
    std::fill(a.begin(), a.end(), 0.0);
    double av = 0, ms = 0;
    overlay(static_cast<int>(t), full, nullptr, 1, a.data(), av, ms, nullptr);
    for (int k = 0; k < K; ++k) if (a[k] > 0) L.areas.emplace_back(k, a[k]);
    L.tot = av;
    total += av;
  }
  left = total;
}

void Engine::reset() {
  for (int t : touched_) burned_[t].clear();
  touched_.clear();
  left = total;
}

void Engine::burn(const std::vector<Trap>& traps) {
  for (const Trap& t : traps) {
    std::vector<LE>& b = burned_[t.tile];
    if (b.empty()) touched_.push_back(t.tile);
    b.push_back({t.x1, t.b1, t.x2, t.b2, K});
    b.push_back({t.x1, t.t1, t.x2, t.t2, K});
    left -= trap_area(t);
  }
  if (left < 0) left = 0;
}

// Overlay of one tile. Layers: 0..K-1 classes, K burned, K+1+j candidate layer j
void Engine::overlay(int t, const TileContent& ct, const std::vector<Layer>* meta, int nl,
                     double* area, double& avail, double& miss, std::vector<Trap>* out) {
  const LTile& L = lt_[t];
  const std::vector<LE>& brn = burned_[t];
  const int c = t % G.nx, r = t / G.nx;
  const double X0 = G.xb(c), X1 = G.xb(c + 1), Y0 = G.yb(r), Y1 = G.yb(r + 1);
  const double tile_area = (X1 - X0) * (Y1 - Y0);

  // candidate covers the whole tile and nothing has burned here yet
  if (L.tot > 0 && brn.empty() && nl == 1 && ct.pieces.empty() && ct.base.size() == 2 &&
      ct.base[0].second == X0 && ct.base[1].second == X1 &&
      (!out || L.tot >= tile_area * (1 - 1e-12))) {
    avail += L.tot; miss += std::max(0.0, tile_area - L.tot);
    if (area) for (const auto& a : L.areas) area[a.first] += a.second;
    if (out) out->push_back({X0, Y0, Y1, X1, Y0, Y1, t});
    return;
  }

  double lo = X1, hi = X0;
  P_.clear(); B_.clear(); xs_.clear();
  for (const LE& e : ct.pieces) {
    lo = std::min(lo, e.x1); hi = std::max(hi, e.x2);
    P_.push_back(e); P_.back().layer += K + 1;
  }
  for (const Base& b : ct.base) {
    lo = std::min(lo, b.second); hi = std::max(hi, b.second);
    B_.emplace_back(b.first + K + 1, b.second);
  }
  if (hi <= lo) return;
  for (const LE& e : L.pieces) if (e.x2 > lo && e.x1 < hi) P_.push_back(e);
  for (const LE& e : brn)      if (e.x2 > lo && e.x1 < hi) P_.push_back(e);
  B_.insert(B_.end(), L.base.begin(), L.base.end());

  // x-events
  const size_t n = P_.size();
  for (const LE& e : P_) { xs_.push_back(e.x1); xs_.push_back(e.x2); }
  for (const Base& b : B_) xs_.push_back(b.second);
  for (size_t i = 0; i < n; ++i) {
    const LE& a = P_[i];
    const double aymin = std::min(a.y1, a.y2), aymax = std::max(a.y1, a.y2);
    for (size_t j = i + 1; j < n; ++j) {
      const LE& b = P_[j];
      const double xa = std::max(a.x1, b.x1), xb = std::min(a.x2, b.x2);
      if (xa >= xb) continue;
      if (std::min(b.y1, b.y2) > aymax || std::max(b.y1, b.y2) < aymin) continue;
      const double ma = (a.y2 - a.y1) / (a.x2 - a.x1), mb = (b.y2 - b.y1) / (b.x2 - b.x1);
      const double da = (a.y1 + ma * (xa - a.x1)) - (b.y1 + mb * (xa - b.x1));
      const double db = (a.y1 + ma * (xb - a.x1)) - (b.y1 + mb * (xb - b.x1));
      if ((da > 0 && db < 0) || (da < 0 && db > 0)) xs_.push_back(xa + (xb - xa) * (da / (da - db)));
    }
  }
  xs_.push_back(lo); xs_.push_back(hi);
  std::sort(xs_.begin(), xs_.end());

  const int NL = K + 1 + nl;
  const double eps = 1e-13 * (X1 - X0);
  open_.clear();
  double a0 = lo;
  for (size_t q = 0; q < xs_.size(); ++q) {
    const double b0 = xs_[q];
    if (b0 <= a0 + eps) continue;
    if (b0 > hi) break;
    const double xm = 0.5 * (a0 + b0), dx = b0 - a0;
    act_.clear();
    for (size_t i = 0; i < n; ++i) {
      const LE& e = P_[i];
      if (e.x1 < xm && e.x2 > xm) {
        const double m = (e.y2 - e.y1) / (e.x2 - e.x1);
        act_.push_back({e.y1 + m * (xm - e.x1), e.y1 + m * (a0 - e.x1), e.y1 + m * (b0 - e.x1),
                        static_cast<int>(i), e.layer});
      }
    }
    std::sort(act_.begin(), act_.end(), [](const Act& u, const Act& v) { return u.ym < v.ym; });
    par_.assign(NL, 0);
    for (const Base& b : B_) if (b.second < xm) par_[b.first] ^= 1;
    int nclass_on = 0, ncand_on = 0;
    for (int k = 0; k < K; ++k) nclass_on += par_[k];
    for (int k = K + 1; k < NL; ++k) ncand_on += par_[k];

    next_.clear();
    double yl = Y0, yr = Y0;
    int bot = -1;               // lower edge of the current run of available area
    bool in_run = false;
    double rl = 0, rr = 0;
    auto close_run = [&](int top, double tl, double tr) {
      in_run = false;
      for (Open& o : open_)
        if (o.bot == bot && o.top == top && o.t.x2 == a0) {
          Open x = o; x.t.x2 = b0; x.t.b2 = rr; x.t.t2 = tr;
          o.top = -99; next_.push_back(x); return;
        }
      next_.push_back({{a0, rl, tl, b0, rr, tr, t}, bot, top});
    };
    for (size_t i = 0; i <= act_.size(); ++i) {
      const bool last = i == act_.size();
      const double zl = last ? Y1 : act_[i].yl, zr = last ? Y1 : act_[i].yr;
      // state of the region between the previous edge and this one
      bool cand = false;
      if (ncand_on > 0) {
        if (nl == 1) cand = true;
        else for (int j = 0; j < nl && !cand; ++j) {
          if ((*meta)[j].neg || !par_[K + 1 + j]) continue;
          cand = true;
          for (int u = 0; u < nl; ++u)
            if ((*meta)[u].neg && (*meta)[u].group == (*meta)[j].group && par_[K + 1 + u]) { cand = false; break; }
        }
      }
      const bool av = cand && nclass_on > 0 && !par_[K];
      if (cand) {
        const double ar = std::max(0.0, 0.5 * ((zl - yl) + (zr - yr)) * dx);
        if (av) {
          avail += ar;
          if (area) { int k = 0; while (!par_[k]) ++k; area[k] += ar; }
        } else miss += ar;
      }
      if (out) {
        if (av && !in_run) { in_run = true; bot = i == 0 ? -1 : act_[i - 1].id; rl = yl; rr = yr; }
        else if (!av && in_run) close_run(act_[i - 1].id, yl, yr);
      }
      if (last) { if (out && in_run) close_run(-2, Y1, Y1); break; }
      char& p = par_[act_[i].layer];
      p ^= 1;
      if (act_[i].layer < K) nclass_on += p ? 1 : -1;
      else if (act_[i].layer > K) ncand_on += p ? 1 : -1;
      yl = zl; yr = zr;
    }
    if (out) {
      for (const Open& o : open_) if (o.top != -99) out->push_back(o.t);
      open_.swap(next_);
    }
    a0 = b0;
  }
  if (out) for (const Open& o : open_) out->push_back(o.t);
}

double Engine::eval(const std::vector<Layer>& cand, double* area, std::vector<Trap>* out,
                    double* missing, double max_missing) {
  slot_tile_.clear();
  auto slot = [&](int t) -> TileContent& {
    int s = slot_of_[t];
    if (s < 0) {
      s = static_cast<int>(slot_tile_.size());
      slot_of_[t] = s; slot_tile_.push_back(t);
      if (static_cast<size_t>(s) >= slots_.size()) slots_.emplace_back();
      slots_[s].pieces.clear(); slots_[s].base.clear();
    }
    return slots_[s];
  };
  const int nl = static_cast<int>(cand.size());
  for (int j = 0; j < nl; ++j)
    bin_edges(G, cand[j].segs,
              [&](int t, double x1, double y1, double x2, double y2) { slot(t).pieces.push_back({x1, y1, x2, y2, j}); },
              [&](int t, double x) { slot(t).base.emplace_back(j, x); });
  double avail = 0, miss = 0;
  bool stop = false;
  for (size_t s = 0; s < slot_tile_.size(); ++s) {
    const int t = slot_tile_[s];
    slot_of_[t] = -1;
    if (stop) continue;
    overlay(t, slots_[s], &cand, nl, area, avail, miss, out);
    if (max_missing >= 0 && miss > max_missing) stop = true;
  }
  if (missing) *missing = miss;
  return avail;
}

int Engine::class_at(double x, double y) const {
  if (x < 0 || y < 0 || x >= G.w || y >= G.h) return -1;
  const LTile& L = lt_[G.col(x) + static_cast<size_t>(G.row(y)) * G.nx];
  static thread_local std::vector<char> p;
  p.assign(K, 0);
  for (const Base& b : L.base) if (b.second <= x) p[b.first] ^= 1;
  for (const LE& e : L.pieces)
    if (e.x1 <= x && x < e.x2 && e.y1 + (e.y2 - e.y1) / (e.x2 - e.x1) * (x - e.x1) <= y) p[e.layer] ^= 1;
  for (int k = 0; k < K; ++k) if (p[k]) return k;
  return -1;
}

bool Engine::burned_at(double x, double y) const {
  if (x < 0 || y < 0 || x >= G.w || y >= G.h) return false;
  const std::vector<LE>& b = burned_[G.col(x) + static_cast<size_t>(G.row(y)) * G.nx];
  bool in = false;
  for (const LE& e : b)
    if (e.x1 <= x && x < e.x2 && e.y1 + (e.y2 - e.y1) / (e.x2 - e.x1) * (x - e.x1) <= y) in = !in;
  return in;
}

} // namespace fv
