skip_if_not_installed("terra")
d <- firesel_example(as = "polygons")
total <- sum(d$observed) / 1e4

test_that("every model burns the observed area under every boundary", {
  r <- suppressMessages(selection_test(d, "all", 5, c("clip", "torus", "relocate"),
                                         seed = 1, verbose = FALSE))
  expect_length(r$counts, 39)
  for (k in names(r$counts))
    expect_true(all(abs(rowSums(r$counts[[k]]) / total - 1) < 0.0011), info = k)
  expect_false(any(r$shortfall$runs_short > 0))
  expect_true(all(r$summary$p_value > 0 & r$summary$p_value <= 1))
})

test_that("fires do not overlap and maps show the tested areas", {
  land <- terra::unwrap(d$layers$landscape)
  for (b in c("clip", "relocate")) {
    r <- selection_test(d, c("blocks", "shift", "fractal_holes"), 2, b, seed = 3,
                          keep_grids = 1, verbose = FALSE)
    for (k in names(r$grids)) {
      v <- r$grids[[k]][[1]]
      expect_equal(sum(terra::expanse(v, transform = FALSE)),
                   terra::expanse(terra::aggregate(v), transform = FALSE), tolerance = 1e-5)
      i <- terra::intersect(land, v)
      a <- tapply(terra::expanse(i, transform = FALSE), factor(i$cls, 1:4), sum, default = 0) / 1e4
      expect_equal(as.vector(a), unname(r$counts[[k]][1, ]), tolerance = 1e-4, info = k)
    }
  }
})

test_that("shift keeps the size of every fire", {
  s <- simulate_fires(d, "shift", seed = 5)[[1]]
  expect_equal(terra::expanse(s, transform = FALSE)[order(s$fire)], d$fire_sizes, tolerance = 2e-3)
})

test_that("random points burn in proportion to availability", {
  r <- selection_test(d, "random_points", 400, seed = 1, verbose = FALSE)
  s <- summary(r)
  expect_true(all(abs(s$sim_mean - s$expected) < 4 * s$sim_sd / sqrt(400)))
})

test_that("seeds, grain, autocorrelation and shortfall", {
  f <- function(...) selection_test(d, c("shift", "walks"), 5, seed = 9, verbose = FALSE, ...)
  expect_identical(f()$counts, f()$counts)
  expect_equal(f(grain = 200)$settings$grain, 200)
  r <- f(autocorrelation = TRUE, lags = 1:3)
  expect_equal(r$autocorrelation$observed, fire_autocorrelation(d, lags = 1:3))
  expect_gt(r$autocorrelation$observed$moran[1], 0.5)
  expect_error(f(grain = 0.1), "larger")
  # a fire as large as the study area cannot be turned and still fit
  sq <- terra::vect("POLYGON ((0 0, 1000 0, 1000 200, 0 200, 0 0))", crs = "EPSG:2100"); sq$k <- 1
  one <- fire_data(sq, sq, landscape_field = "k")
  expect_warning(selection_test(one, "shift", 3, seed = 1, verbose = FALSE,
                                  params = sim_params(max_tries = 20)), "burned less")
})
