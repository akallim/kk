skip_if_not_installed("terra")
crs <- "EPSG:2100"
sq <- function(x0, y0, x1, y1) sprintf("POLYGON ((%g %g, %g %g, %g %g, %g %g, %g %g))", x0, y0, x1, y0, x1, y1, x0, y1, x0, y0)
land <- terra::vect(c(sq(0, 0, 500, 1000), sq(500, 0, 1000, 1000)), crs = crs)
land$cover <- c("forest", "shrub")
area <- function(v) terra::expanse(v, transform = FALSE)

test_that("areas are exact", {
  f <- terra::vect(c(sq(450, 100, 650, 200), sq(700, 700, 733, 711)), crs = crs)
  d <- fire_data(land, f, landscape_field = "cover", area_unit = "map")
  expect_equal(d$class_labels, c("forest", "shrub"))
  expect_equal(d$available, c(5e5, 5e5))
  expect_equal(d$burned_by_fire, rbind(c(5000, 15000), c(0, 363)))
})

test_that("holes, multipart fires, overlaps and classes agree with GEOS", {
  f <- terra::vect(c("POLYGON ((100 100, 700 130, 620 640, 90 500, 100 100), (200 200, 400 210, 390 400, 210 380, 200 200))",
                     sq(600, 500, 900, 900), sq(20, 800, 120, 950)), crs = crs)
  f$id <- c("a", "b", "a")
  expect_message(d <- fire_data(land, f, landscape_field = "cover", fire_field = "id"), "overlap")
  expect_equal(d$nfires, 2)
  expect_equal(sum(d$fire_sizes), area(terra::aggregate(f)), tolerance = 1e-10)
  g <- area(terra::intersect(land, terra::aggregate(f)))
  expect_equal(d$observed, g, tolerance = 1e-10)
  b <- fire_data(land, f, landscape_field = "cover", fire_type = "binary")
  expect_equal(b$nfires, 2)
})

test_that("burned ground outside the study area is dropped", {
  f <- terra::vect(sq(900, 0, 1100, 100), crs = crs)
  expect_warning(d <- fire_data(land, f, landscape_field = "cover"), "outside")
  expect_equal(d$observed, c(0, 10000))
  sa <- terra::vect(sq(0, 0, 1000, 500), crs = crs)
  d <- suppressWarnings(fire_data(land, f, landscape_field = "cover", study_area = sa))
  expect_equal(sum(d$available), 5e5)
})

test_that("shapefiles can be read, in another coordinate system too", {
  dir <- tempfile(); dir.create(dir)
  shp <- firesel_example(as = "shapefiles", dir = dir)
  d <- fire_data(shp[1], shp[2], landscape_field = "cover", fire_field = "fire_id")
  expect_equal(d$observed, firesel_example(as = "polygons")$observed, tolerance = 1e-6)
  ll <- terra::project(terra::vect(shp[2]), "EPSG:4326")
  expect_message(d2 <- suppressWarnings(fire_data(shp[1], ll, landscape_field = "cover", fire_field = "fire_id")), "Projecting")
  expect_equal(d2$observed, d$observed, tolerance = 1e-3)
  expect_error(fire_data(terra::project(land, "EPSG:4326"), ll, landscape_field = "cover"), "degrees")
})

test_that("errors are helpful", {
  f <- terra::vect(sq(0, 0, 10, 10), crs = crs)
  expect_error(fire_data(land, f), "landscape_field")
  expect_error(fire_data(land, f, landscape_field = "nope"), "cover")
  expect_error(fire_data("missing.shp", f, landscape_field = "cover"), "not found")
  expect_error(fire_data(land, terra::shift(f, 1e5), landscape_field = "cover"), "do not overlap")
})
