skip_if_not_installed("terra")
crs <- "EPSG:2100"
lay <- firesel_example(as = "layers")
grid <- terra::rast(ext = terra::ext(lay$landscape), resolution = 100, crs = crs)
lay$landscape$code <- seq_len(nrow(lay$landscape))
land_r <- terra::rasterize(lay$landscape, grid, "code")
fire_r <- terra::rasterize(lay$fires, grid, "fire_id", fun = "min")
f <- function(...) suppressWarnings(suppressMessages(fire_data(...)))
is_poly <- function(d) inherits(d, "fire_data_polygons")

test_that("the approach follows the input types", {
  expect_false(is_poly(f(land_r, fire_r)))
  expect_false(is_poly(f(land_r, lay$fires, fire_field = "fire_id")))
  expect_false(is_poly(f(lay$landscape, fire_r, landscape_field = "code")))
  expect_true(is_poly(f(lay$landscape, lay$fires, landscape_field = "code")))
  expect_message(d <- fire_data(lay$landscape, lay$fires, landscape_field = "code", resolution = 200),
                 "converted to cells")
  expect_false(is_poly(d))
  expect_false(is_poly(f(lay$landscape, lay$fires, landscape_field = "code", approach = "cells", resolution = 200)))
})

test_that("mixed input gives the same as fire_data_vector()", {
  a <- f(land_r, lay$fires, fire_field = "fire_id")
  b <- suppressWarnings(suppressMessages(fire_data_vector(land_r, lay$fires, fire_field = "fire_id")))
  expect_equal(a$fire_id, b$fire_id); expect_equal(a$cls, b$cls)
})

test_that("files are recognised by type", {
  dir <- tempfile(); dir.create(dir)
  shp <- firesel_example(as = "shapefiles", dir = dir)
  tif <- file.path(dir, c("l.tif", "f.asc"))
  terra::writeRaster(land_r, tif[1]); terra::writeRaster(fire_r, tif[2], datatype = "INT4S", NAflag = -9999)
  expect_true(is_poly(f(shp[1], shp[2], landscape_field = "cover", fire_field = "fire_id")))
  d <- f(tif[1], tif[2])
  expect_equal(d$observed, f(land_r, fire_r)$observed)
  expect_false(is_poly(f(tif[1], shp[2], fire_field = "fire_id")))
  expect_error(fire_data("none.tif", tif[2]), "not found")
})

test_that("rasters analysed as polygons keep their cell areas", {
  c1 <- f(land_r, fire_r)
  p <- f(land_r, fire_r, approach = "polygons")
  expect_true(is_poly(p))
  expect_equal(p$nfires, c1$nfires)
  expect_equal(p$available / 1e4, c1$available * c1$cell$area, tolerance = 1e-9)
  expect_equal(p$observed / 1e4, c1$observed * c1$cell$area, tolerance = 1e-9)
  # raster landscape with the true fire perimeters
  m <- f(land_r, lay$fires, fire_field = "fire_id", approach = "polygons")
  inside <- terra::crop(terra::aggregate(lay$fires), terra::aggregate(terra::as.polygons(land_r)))
  expect_equal(sum(m$fire_sizes), terra::expanse(inside, transform = FALSE), tolerance = 1e-9)
})

test_that("cell areas are added to the summary when known", {
  d <- f(land_r, fire_r)
  expect_equal(d$cell$area, prod(terra::res(land_r)) / 1e4)
  r <- suppressWarnings(selection_test(d, "random_points", 20, seed = 1, verbose = FALSE))
  s <- summary(r)
  expect_equal(s$observed_ha, s$observed * d$cell$area)
  expect_output(print(r), "observed_ha")
  m <- firesel_example(as = "matrices")
  expect_null(fire_data(m$landscape, m$fires)$cell)
  expect_equal(fire_data(m$landscape, m$fires, cell_size = 250)$cell$area, 6.25)
  nocrs <- land_r; terra::crs(nocrs) <- ""
  nof <- fire_r; terra::crs(nof) <- ""
  expect_message(d <- suppressWarnings(fire_data(nocrs, nof)), "metres")
  expect_equal(d$cell$area, prod(terra::res(land_r)) / 1e4)
  ll <- terra::rast(matrix(1:4, 2), extent = terra::ext(20, 21, 38, 39), crs = "EPSG:4326")
  expect_null(fire_data(ll, ll)$cell)
})

test_that("rasters on different grids are aligned", {
  small <- terra::crop(fire_r, terra::ext(fire_r) - 1000)
  expect_message(d <- suppressWarnings(fire_data(land_r, small)), "Resampling")
  expect_equal(c(d$nrow, d$ncol), c(terra::nrow(land_r), terra::ncol(land_r)))
})

test_that("options of the other approach are not ignored silently", {
  d <- f(land_r, fire_r)
  t <- function(...) suppressMessages(selection_test(d, "shift", 3, seed = 1, verbose = FALSE, ...))
  expect_warning(t(grain = 50), "polygon")
  expect_warning(t(params = sim_params(rotation = "none")), "8 orientations")
  m <- firesel_example(as = "matrices")
  expect_error(fire_data(m$landscape, lay$fires), "no coordinates")
  expect_error(fire_data(m$landscape, m$fires, approach = "polygons"), "no coordinates")
})

test_that("plots work for both", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (d in list(firesel_example(), firesel_example(as = "polygons"))) {
    expect_no_error(plot(d))
    r <- suppressWarnings(selection_test(d, c("shift", "walks"), 5, seed = 1, verbose = FALSE,
                                         autocorrelation = TRUE, lags = 1:3))
    expect_no_error(plot(r)); expect_no_error(plot(r, "autocorrelation"))
    expect_output(print(d), "study area"); expect_output(print(r), "iterations")
  }
})

test_that("a fire covering most of the study area is flagged", {
  m <- firesel_example(as = "matrices")
  m$fires[m$fires == 0] <- -5                 # "unburned" value not declared
  suppressWarnings(expect_warning(fire_data(m$landscape, m$fires), "not burned"))
  expect_no_warning(fire_data(m$landscape, m$fires, unburned = -5))
})

test_that("fires lost in the conversion to cells are reported", {
  big <- terra::aggregate(land_r, 4, fun = "modal")
  expect_message(d <- suppressWarnings(fire_data(big, lay$fires, fire_field = "fire_id")), "fires were lost")
  expect_lt(d$nfires, nrow(lay$fires))
  p <- f(big, lay$fires, fire_field = "fire_id", approach = "polygons")
  expect_equal(p$nfires, nrow(lay$fires))
})
