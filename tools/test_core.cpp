// Stand-alone tests for the firesel C++ core (no R needed).
#include "../src/core.h"
#include <random>
#include <cstdio>
#include <cmath>
#include <chrono>
#include <map>
#include <string>

using namespace firesel;

struct MtRng : Rng {
  std::mt19937_64 g; std::uniform_real_distribution<double> d{0.0, 1.0};
  explicit MtRng(unsigned s) : g(s) {}
  double unif() override { return d(g); }
};

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { ++failures; std::printf("FAIL: " __VA_ARGS__); std::printf("\n"); } } while (0)

int main(int argc, char** argv) {
  const int iters = argc > 1 ? std::atoi(argv[1]) : 30;
  const int nc = 180, nr = 130;
  MtRng rng(42);

  // irregular study area: ellipse with a notch and a lake; 5 classes in bands+noise
  std::vector<int> cls(nc * nr, -1);
  for (int y = 0; y < nr; ++y)
    for (int x = 0; x < nc; ++x) {
      double ex = (x - nc / 2.0) / (nc * 0.48), ey = (y - nr / 2.0) / (nr * 0.47);
      bool in = ex * ex + ey * ey < 1.0;
      if (x > 120 && y < 40) in = false;                                   // notch
      if ((x - 60) * (x - 60) + (y - 70) * (y - 70) < 150) in = false;      // lake
      if (in) {
        int k = (int)((x + 0.6 * y) / 50.0 + std::sin(y / 7.0)) % 5;
        if (rng.unif() < 0.1) k = rng.below(5);
        cls[x + y * nc] = k;
      }
    }
  Landscape L = make_landscape(nc, nr, cls);

  // fires: a big blob, several blobs, single cells, a 1-cell-wide line
  std::vector<int> fid(nc * nr, 0);
  int nf = 0;
  auto blob = [&](int cx, int cy, int r) {
    ++nf;
    for (int y = cy - r; y <= cy + r; ++y)
      for (int x = cx - r; x <= cx + r; ++x)
        if (x >= 0 && y >= 0 && x < nc && y < nr && cls[x + y * nc] >= 0 && fid[x + y * nc] == 0 &&
            (x - cx) * (x - cx) + (y - cy) * (y - cy) <= r * r + rng.below(r + 1))
          fid[x + y * nc] = nf;
  };
  blob(90, 60, 14);
  for (int i = 0; i < 15; ++i) blob(20 + rng.below(140), 20 + rng.below(90), 1 + rng.below(5));
  for (int i = 0; i < 6; ++i) { int x = 15 + rng.below(150), y = 15 + rng.below(100);
    if (cls[x + y * nc] >= 0 && fid[x + y * nc] == 0) { ++nf; fid[x + y * nc] = nf; } }
  ++nf; for (int y = 30; y < 55; ++y) if (cls[40 + y * nc] >= 0 && fid[40 + y * nc] == 0) fid[40 + y * nc] = nf;
  ++nf; for (int x = 100; x < 130; ++x) if (cls[x + 100 * nc] >= 0 && fid[x + 100 * nc] == 0) fid[x + 100 * nc] = nf;

  std::vector<Shape> shapes = extract_shapes(nc, nr, fid, nf);
  long long total = 0;
  for (auto& s : shapes) total += s.size();
  std::printf("grid %dx%d, study area %lld cells, %d fires, %lld burned cells\n",
              nc, nr, L.nvalid, nf, total);

  std::vector<double> avail = class_counts(L, std::vector<int>(nc * nr, 1));
  std::vector<double> obs = class_counts(L, fid);

  Params P;
  const char* bname[3] = {"clip", "torus", "relocate"};
  for (int b = 0; b < 3; ++b) {
    for (int m = 0; m < N_METHODS; ++m) {
      Simulator sim(L, shapes, (Boundary)b, P, rng);
      auto t0 = std::chrono::steady_clock::now();
      int short_runs = 0; long long short_cells = 0;
      std::vector<double> mean(L.nclass, 0);
      for (int it = 0; it < iters; ++it) {
        sim.run((Method)m);
        const auto& B = sim.burned();
        long long nb = 0;
        std::map<int, int> per;
        for (int c = 0; c < nc * nr; ++c)
          if (B[c] > 0) {
            ++nb; ++per[B[c]];
            CHECK(cls[c] >= 0, "%s/%s burned outside study area", bname[b], method_name(m));
          }
        CHECK(nb == sim.placed(), "%s/%s placed %lld but grid has %lld", bname[b], method_name(m), sim.placed(), nb);
        CHECK(sim.placed() <= sim.requested(), "%s/%s placed more than requested", bname[b], method_name(m));
        bool one = (m == ONE_BLOCK || m == ONE_CIRCLE || m == ONE_WALK || m == ONE_CLUSTERED_WALK);
        if (!one) for (auto& kv : per)
          CHECK(kv.second <= shapes[kv.first - 1].size(), "%s/%s fire %d too big", bname[b], method_name(m), kv.first);
        if (sim.placed() < sim.requested()) { ++short_runs; short_cells += sim.requested() - sim.placed(); }
        std::vector<double> cc = class_counts(L, B);
        for (int k = 0; k < L.nclass; ++k) mean[k] += cc[k] / iters;
      }
      double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / iters;
      std::printf("%-9s %-19s %7.2f ms/iter  short runs %3d/%d (avg %.1f cells)  mean by class:",
                  bname[b], method_name(m), ms, short_runs, iters,
                  short_runs ? (double)short_cells / short_runs : 0.0);
      for (int k = 0; k < L.nclass; ++k) std::printf(" %6.1f", mean[k]);
      std::printf("\n");
    }
  }
  std::printf("expected (proportional):                                                 ");
  for (int k = 0; k < L.nclass; ++k) std::printf(" %6.1f", avail[k] / L.nvalid * total);
  std::printf("\nobserved:                                                                ");
  for (int k = 0; k < L.nclass; ++k) std::printf(" %6.1f", obs[k]);
  std::printf("\n");

  // autocorrelation: queen of a checkerboard-free random pattern ~ 0; of blob > 0
  std::vector<int> lags = {1, 2, 3, 5, 8};
  std::vector<int> qx = {-1, -1, -1, 0, 0, 1, 1, 1}, qy = {-1, 0, 1, -1, 1, -1, 0, 1};
  Autocorr A = autocorrelation(L, fid, lags, qx, qy, false);
  Autocorr R = autocorrelation(L, fid, lags, qx, qy, true);
  Simulator rp(L, shapes, CLIP, P, rng); rp.run(RANDOM_POINTS);
  Autocorr Z = autocorrelation(L, rp.burned(), lags, qx, qy, false);
  std::printf("Moran observed queen:"); for (double v : A.moran) std::printf(" %.3f", v);
  std::printf("\nMoran observed ring: "); for (double v : R.moran) std::printf(" %.3f", v);
  std::printf("\nMoran random points: "); for (double v : Z.moran) std::printf(" %.3f", v);
  std::printf("\n");
  CHECK(A.moran[0] > 0.3, "observed Moran lag1 should be clearly positive");
  CHECK(std::fabs(Z.moran[0]) < 0.05, "random points Moran lag1 should be ~0");

  std::printf("%s (%d failures)\n", failures ? "TESTS FAILED" : "ALL TESTS PASSED", failures);
  return failures ? 1 : 0;
}
