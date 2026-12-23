make_data <- function() {
  set.seed(1)
  nr <- 40; nc <- 50
  land <- matrix(sample(1:4, nr * nc, replace = TRUE), nr, nc)
  land[1:8, 40:50] <- NA                      # irregular study area
  fires <- matrix(0, nr, nc)
  fires[10:16, 10:20] <- 7                    # ids need not be consecutive
  fires[30, 5:25] <- 3                        # one-cell-wide fire
  fires[25, 40] <- 11                         # single-cell fire
  fires[2, 45] <- 5                           # outside the study area -> dropped
  suppressWarnings(fire_data(land, fires))
}

test_that("fire_data prepares the inputs", {
  d <- make_data()
  expect_s3_class(d, "fire_data")
  expect_equal(d$nfires, 3)
  expect_equal(sum(d$fire_sizes), 7 * 11 + 21 + 1)
  expect_equal(sum(d$observed), sum(d$fire_sizes))
  expect_warning(fire_data(matrix(c(NA, 1, 1, 1), 2), matrix(c(1, 0, 0, 0), 2) + matrix(c(0, 2, 0, 0), 2)),
                 "outside the study area")
})

test_that("binary fires are split into patches", {
  land <- matrix(1, 10, 10)
  f <- matrix(0, 10, 10); f[2:3, 2:3] <- 1; f[7:8, 7:8] <- 1
  d <- fire_data(land, f, fire_type = "binary")
  expect_equal(d$nfires, 2)
})

test_that("every method and boundary runs and keeps the burned area", {
  d <- make_data()
  for (b in c("clip", "torus", "relocate")) {
    res <- suppressWarnings(suppressMessages(
      selection_test(d, iterations = 5, boundary = b, verbose = FALSE, seed = 2)))
    expect_s3_class(res, "selection_test")
    expect_equal(nrow(res$summary), length(firesel_methods()) * d$nclass)
    tot <- vapply(res$counts, function(m) mean(rowSums(m)), numeric(1))
    short <- res$shortfall$mean_shortfall
    expect_equal(unname(tot + short), rep(sum(d$fire_sizes), length(tot)))
  }
})

test_that("seed makes results reproducible", {
  d <- make_data()
  a <- selection_test(d, methods = "walks", iterations = 10, seed = 5, verbose = FALSE)
  b <- selection_test(d, methods = "walks", iterations = 10, seed = 5, verbose = FALSE)
  expect_identical(a$counts, b$counts)
})

test_that("random points match the proportional expectation", {
  d <- make_data()
  res <- selection_test(d, methods = "random_points", iterations = 400, seed = 1, verbose = FALSE)
  s <- res$summary
  expect_true(all(abs(s$sim_mean - s$expected) < 3 * s$sim_sd / sqrt(400) + 0.5))
})

test_that("autocorrelation and neighbourhoods work", {
  d <- make_data()
  q <- fire_autocorrelation(d, lags = 1:3)
  expect_true(q$moran[1] > 0.3)
  r <- fire_autocorrelation(d, lags = 1:3, neighbourhood = "ring")
  k <- fire_autocorrelation(d, lags = 1:3, neighbourhood = matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3))
  rk <- fire_autocorrelation(d, lags = 1:3, neighbourhood = "rook")
  expect_equal(k$moran, rk$moran)
  res <- selection_test(d, methods = c("random_points", "shift"), iterations = 20,
                        autocorrelation = TRUE, lags = 1:4, seed = 1, verbose = FALSE)
  expect_equal(dim(res$autocorrelation$simulated[["shift:clip"]]$moran), c(20L, 4L))
})

test_that("simulate_fires returns grids", {
  d <- make_data()
  g <- simulate_fires(d, "shift", n = 2, seed = 1)
  expect_length(g, 2)
  expect_equal(sum(g[[1]] > 0, na.rm = TRUE), sum(d$fire_sizes))
})
