#include <Rcpp.h>
#include <cmath>
#include "overlay.h"
#include "poly_sim.h"
using namespace Rcpp;
using namespace fv;

namespace {

struct RRng : Rng { double unif() override { return ::unif_rand(); } };

// matrix with columns ring, layer (0-based), x, y; consecutive rows of the same
// ring form an edge
void read_edges(const NumericMatrix& g, std::vector<Seg>& s, std::vector<int>& layer) {
  const int n = g.nrow();
  for (int i = 0; i + 1 < n; ++i)
    if (g(i, 0) == g(i + 1, 0)) {
      s.push_back({g(i, 2), g(i, 3), g(i + 1, 2), g(i + 1, 3)});
      layer.push_back(static_cast<int>(g(i, 1)));
    }
}

Grid tile_grid(double w, double h, size_t nseg) {
  const double n = std::min(250000.0, std::max(900.0, nseg / 3.0));
  const double s = std::sqrt(w * h / n);
  return Grid(w, h, std::max(1, (int)std::ceil(w / s)), std::max(1, (int)std::ceil(h / s)));
}

// Moran's I and semivariance of points on the lattice (as in firesel)
void autocorr(int nc, int nr, const std::vector<signed char>& v, const IntegerVector& lags,
              const IntegerVector& odx, const IntegerVector& ody, bool ring,
              double* moran, double* semi, double* pairs) {
  double n = 0, B = 0;
  for (signed char a : v) if (a >= 0) { n += 1; B += a; }
  const double mean = n > 0 ? B / n : 0, ssq = B * (1 - mean) * (1 - mean) + (n - B) * mean * mean;
  std::vector<int> ox, oy;
  for (int k = 0; k < lags.size(); ++k) {
    const int L = lags[k];
    ox.clear(); oy.clear();
    if (ring) {
      for (int dx = -L - 1; dx <= L + 1; ++dx) for (int dy = -L - 1; dy <= L + 1; ++dy) {
        const double d = std::sqrt((double)dx * dx + (double)dy * dy);
        if (d > L - 0.5 && d <= L + 0.5) { ox.push_back(dx); oy.push_back(dy); }
      }
    } else for (int j = 0; j < odx.size(); ++j) { ox.push_back(odx[j] * L); oy.push_back(ody[j] * L); }
    double W = 0, num = 0, diff = 0;
    for (size_t j = 0; j < ox.size(); ++j) {
      long long c11 = 0, c10 = 0, c00 = 0;
      const int xa = std::max(0, -ox[j]), xb = std::min(nc, nc - ox[j]);
      for (int y = std::max(0, -oy[j]); y < std::min(nr, nr - oy[j]); ++y) {
        const signed char* p = &v[(size_t)y * nc];
        const signed char* q = &v[(size_t)(y + oy[j]) * nc];
        for (int x = xa; x < xb; ++x) {
          const signed char a = p[x], b = q[x + ox[j]];
          if (a < 0 || b < 0) continue;
          if (a + b == 2) ++c11; else if (a + b == 1) ++c10; else ++c00;
        }
      }
      W += c11 + c10 + c00; diff += c10;
      num += c11 * (1 - mean) * (1 - mean) - c10 * mean * (1 - mean) + c00 * mean * mean;
    }
    moran[k] = (W > 0 && ssq > 0) ? n * num / (W * ssq) : NA_REAL;
    semi[k] = W > 0 ? diff / (2 * W) : NA_REAL;
    if (pairs) pairs[k] = W;
  }
}

std::vector<signed char> lattice_inside(const Engine& E, int nc, int nr) {
  std::vector<signed char> v((size_t)nc * nr, -1);
  for (int r = 0; r < nr; ++r) for (int c = 0; c < nc; ++c)
    if (E.class_at((c + 0.5) * E.G.w / nc, (r + 0.5) * E.G.h / nr) >= 0) v[c + (size_t)r * nc] = 0;
  return v;
}
void lattice_burned(const Engine& E, int nc, int nr, const std::vector<signed char>& in, std::vector<signed char>& v) {
  v = in;
  for (int r = 0; r < nr; ++r) for (int c = 0; c < nc; ++c) {
    const size_t i = c + (size_t)r * nc;
    if (in[i] >= 0 && E.burned_at((c + 0.5) * E.G.w / nc, (r + 0.5) * E.G.h / nr)) v[i] = 1;
  }
}

} // namespace

// Exact burned area per fire and class
// [[Rcpp::export]]
List cpp_poly_overlay(NumericMatrix land, int K, NumericMatrix fires, int nfires, double w, double h) {
  std::vector<Seg> s; std::vector<int> l;
  read_edges(land, s, l);
  Engine E(tile_grid(w, h, s.size()), K, s, l);
  NumericVector avail(K);
  for (int t = 0; t < E.G.nx * E.G.ny; ++t) for (const auto& a : E.tile_areas(t)) avail[a.first] += a.second;
  std::vector<Seg> fs; std::vector<int> fl;
  read_edges(fires, fs, fl);
  std::vector<std::vector<Layer>> F(nfires, std::vector<Layer>(1));
  for (size_t i = 0; i < fs.size(); ++i) F[fl[i]][0].segs.push_back(fs[i]);
  NumericMatrix obs(nfires, K);
  std::vector<double> a(K);
  for (int f = 0; f < nfires; ++f) {
    std::fill(a.begin(), a.end(), 0.0);
    E.eval(F[f], a.data(), nullptr);
    for (int k = 0; k < K; ++k) obs(f, k) = a[k];
  }
  return List::create(_["available"] = avail, _["burned"] = obs);
}

// Moran / semivariance of the observed fires, sampled at the lattice points
// [[Rcpp::export]]
List cpp_poly_observed_ac(NumericMatrix land, int K, NumericMatrix fires, int nfires, double w, double h,
                     int nc, int nr, IntegerVector lags, IntegerVector odx, IntegerVector ody, bool ring) {
  std::vector<Seg> s, fs; std::vector<int> l, fl;
  read_edges(land, s, l); read_edges(fires, fs, fl);
  Engine E(tile_grid(w, h, s.size()), K, s, l);
  std::vector<std::vector<Layer>> F(nfires, std::vector<Layer>(1));
  for (size_t i = 0; i < fs.size(); ++i) F[fl[i]][0].segs.push_back(fs[i]);
  for (int f = 0; f < nfires; ++f) { std::vector<Trap> t; E.eval(F[f], nullptr, &t); E.burn(t); }
  std::vector<signed char> v;
  lattice_burned(E, nc, nr, lattice_inside(E, nc, nr), v);
  NumericVector m(lags.size()), g(lags.size()), p(lags.size());
  autocorr(nc, nr, v, lags, odx, ody, ring, m.begin(), g.begin(), p.begin());
  return List::create(_["moran"] = m, _["semivar"] = g, _["npairs"] = p);
}

// [[Rcpp::export]]
List cpp_poly_simulate(NumericMatrix land, int K, NumericMatrix fires, NumericVector fire_area, double w, double h,
                  int nc, int nr, int method, int boundary, List params, int iterations,
                  bool do_ac, IntegerVector lags, IntegerVector odx, IntegerVector ody, bool ring, int keep) {
  Params P;
  P.clustered_walk_k = as<double>(params["clustered_walk_k"]);
  P.scott_min_density = as<double>(params["scott_min_density"]);
  P.scott_density = as<double>(params["scott_density"]);
  P.max_tries = as<int>(params["max_tries"]);
  P.walk_stuck = as<int>(params["walk_stuck"]);
  P.clustered_walk_stuck = as<int>(params["clustered_walk_stuck"]);
  P.max_idle_steps = (long long)as<double>(params["max_idle_steps"]);
  P.fit_tolerance = as<double>(params["fit_tolerance"]);
  P.rotation = as<int>(params["rotation_code"]);
  P.reflect = as<bool>(params["reflect"]);
  P.grain = std::sqrt(w * h / nc / nr);

  std::vector<Seg> s, fs; std::vector<int> l, fl;
  read_edges(land, s, l); read_edges(fires, fs, fl);
  const int nf = fire_area.size();
  RRng rng;
  NumericMatrix areas(iterations, K), moran(do_ac ? iterations : 0, lags.size()), semi(do_ac ? iterations : 0, lags.size());
  NumericVector placed(iterations);
  List kept(std::min(keep, iterations));
  std::vector<double> mo(lags.size()), se(lags.size());
  double requested = 0;
  std::vector<signed char> in, v;

  auto store_ac = [&](int i) {
    autocorr(nc, nr, v, lags, odx, ody, ring, mo.data(), se.data(), nullptr);
    for (int k = 0; k < lags.size(); ++k) { moran(i, k) = mo[k]; semi(i, k) = se[k]; }
  };

  if (is_geometric(method)) {
    Engine E(tile_grid(w, h, s.size()), K, s, l);
    if (do_ac) in = lattice_inside(E, nc, nr);
    std::vector<std::vector<Seg>> by(nf);
    for (size_t i = 0; i < fs.size(); ++i) by[fl[i]].push_back(fs[i]);
    std::vector<Shape> F;
    for (int f = 0; f < nf; ++f) F.push_back(shape_from_segs(by[f], fire_area[f]));
    GeoSim S(E, F, boundary, P, rng);
    std::vector<double> a(K);
    for (int i = 0; i < iterations; ++i) {
      checkUserInterrupt();
      std::fill(a.begin(), a.end(), 0.0);
      std::vector<Piece> pc;
      S.run(method, a.data(), i < keep ? &pc : nullptr);
      for (int k = 0; k < K; ++k) areas(i, k) = a[k];
      placed[i] = S.placed; requested = S.requested;
      if (i < keep) {
        NumericMatrix m((int)pc.size(), 7);
        for (int j = 0; j < (int)pc.size(); ++j) {
          const Trap& t = pc[j].t;
          m(j, 0) = pc[j].id; m(j, 1) = t.x1; m(j, 2) = t.b1; m(j, 3) = t.t1; m(j, 4) = t.x2; m(j, 5) = t.b2; m(j, 6) = t.t2;
        }
        kept[i] = m;
      }
      if (do_ac) { lattice_burned(E, nc, nr, in, v); store_ac(i); }
    }
  } else {
    Engine E(Grid(w, h, nc, nr), K, s, l);   // one index tile per grain
    const size_t n = (size_t)nc * nr;
    std::vector<double> tot(n);
    for (size_t c = 0; c < n; ++c) tot[c] = E.tile_total((int)c);
    if (do_ac) in = lattice_inside(E, nc, nr);
    std::vector<double> A(fire_area.begin(), fire_area.end());
    GrainSim S(nc, nr, w * h / n, tot, A, boundary, P, rng);
    for (int i = 0; i < iterations; ++i) {
      checkUserInterrupt();
      S.run(method);
      for (const CellUse& u : S.used())
        for (const auto& a : E.tile_areas(u.cell)) areas(i, a.first) += u.frac * a.second;
      placed[i] = S.placed; requested = S.requested;
      if (i < keep) {
        NumericMatrix m((int)S.used().size(), 3);
        for (int j = 0; j < m.nrow(); ++j) { m(j, 0) = S.used()[j].id; m(j, 1) = S.used()[j].cell; m(j, 2) = S.used()[j].frac; }
        kept[i] = m;
      }
      if (do_ac) {
        v = in;
        for (const CellUse& u : S.used()) if (v[u.cell] >= 0 && u.frac >= 0.5) v[u.cell] = 1;
        store_ac(i);
      }
    }
  }
  return List::create(_["areas"] = areas, _["placed"] = placed, _["requested"] = requested,
                      _["moran"] = moran, _["semivar"] = semi, _["kept"] = kept);
}
