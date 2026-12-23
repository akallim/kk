// Interface between R and the C++ core (core.h / core.cpp).
#include <Rcpp.h>
#include "core.h"

using namespace Rcpp;

namespace {

// R's own generator, so that set.seed() makes runs reproducible
struct RRng : firesel::Rng {
  double unif() override {
    double u = R::unif_rand();
    while (u >= 1.0) u = R::unif_rand();
    return u;
  }
};

firesel::Params params_from_list(const List& p) {
  firesel::Params P;
  if (p.containsElementNamed("clustered_walk_k"))
    P.clustered_walk_k = as<double>(p["clustered_walk_k"]);
  if (p.containsElementNamed("scott_min_density"))
    P.scott_min_density = as<double>(p["scott_min_density"]);
  if (p.containsElementNamed("scott_density"))
    P.scott_density = as<double>(p["scott_density"]);
  if (p.containsElementNamed("max_tries"))
    P.max_tries = as<int>(p["max_tries"]);
  if (p.containsElementNamed("walk_stuck"))
    P.walk_stuck = as<int>(p["walk_stuck"]);
  if (p.containsElementNamed("clustered_walk_stuck"))
    P.clustered_walk_stuck = as<int>(p["clustered_walk_stuck"]);
  if (p.containsElementNamed("max_idle_steps"))
    P.max_idle_steps = static_cast<long long>(as<double>(p["max_idle_steps"]));
  return P;
}

std::vector<int> to_std(const IntegerVector& v) {
  return std::vector<int>(v.begin(), v.end());
}

} // namespace

// [[Rcpp::export]]
List cpp_run_method(int ncol, int nrow, IntegerVector cls, IntegerVector fire_id,
                    int nfires, int nclass, int method, int boundary, List params,
                    int iterations, bool do_autocorr, IntegerVector lags,
                    IntegerVector odx, IntegerVector ody, bool ring, int keep) {
  if (method < 0 || method >= firesel::N_METHODS) stop("unknown method");
  if (boundary < 0 || boundary > 2) stop("unknown boundary");
  const R_xlen_t m = static_cast<R_xlen_t>(ncol) * nrow;
  if (cls.size() != m || fire_id.size() != m) stop("grid size mismatch");

  firesel::Landscape L = firesel::make_landscape(ncol, nrow, to_std(cls));
  L.nclass = nclass;
  std::vector<firesel::Shape> shapes =
    firesel::extract_shapes(ncol, nrow, to_std(fire_id), nfires);
  firesel::Params P = params_from_list(params);
  RRng rng;
  firesel::Simulator sim(L, shapes, static_cast<firesel::Boundary>(boundary), P, rng);

  std::vector<int> lg = to_std(lags), ox = to_std(odx), oy = to_std(ody);
  const int nlag = do_autocorr ? static_cast<int>(lg.size()) : 0;

  NumericMatrix counts(iterations, nclass);
  NumericVector placed(iterations), requested(iterations);
  NumericMatrix moran(iterations, nlag), semivar(iterations, nlag);
  List grids(keep < iterations ? keep : iterations);

  for (int it = 0; it < iterations; ++it) {
    checkUserInterrupt();
    sim.run(static_cast<firesel::Method>(method));
    const std::vector<int>& B = sim.burned();
    std::vector<double> cc = firesel::class_counts(L, B);
    for (int k = 0; k < nclass; ++k) counts(it, k) = cc[k];
    placed[it] = static_cast<double>(sim.placed());
    requested[it] = static_cast<double>(sim.requested());
    if (do_autocorr) {
      firesel::Autocorr A = firesel::autocorrelation(L, B, lg, ox, oy, ring);
      for (int k = 0; k < nlag; ++k) { moran(it, k) = A.moran[k]; semivar(it, k) = A.semivar[k]; }
    }
    if (it < grids.size()) grids[it] = IntegerVector(B.begin(), B.end());
  }
  return List::create(_["counts"] = counts, _["placed"] = placed,
                      _["requested"] = requested, _["moran"] = moran,
                      _["semivar"] = semivar, _["grids"] = grids);
}

// [[Rcpp::export]]
List cpp_autocorrelation(int ncol, int nrow, IntegerVector cls, IntegerVector burned,
                         IntegerVector lags, IntegerVector odx, IntegerVector ody,
                         bool ring) {
  firesel::Landscape L = firesel::make_landscape(ncol, nrow, to_std(cls));
  firesel::Autocorr A = firesel::autocorrelation(L, to_std(burned), to_std(lags),
                                                 to_std(odx), to_std(ody), ring);
  return List::create(_["moran"] = wrap(A.moran), _["semivar"] = wrap(A.semivar),
                      _["npairs"] = wrap(A.npairs));
}

// [[Rcpp::export]]
IntegerVector cpp_label_patches(int ncol, int nrow, IntegerVector burned, int directions) {
  std::vector<int> id;
  firesel::label_patches(ncol, nrow, to_std(burned), directions, id);
  return IntegerVector(id.begin(), id.end());
}
