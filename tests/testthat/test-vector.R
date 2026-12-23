make_polys <- function() {
  crs <- "EPSG:2100"   # Greek Grid; any projected system works
  land <- terra::vect(c("POLYGON ((0 0, 500 0, 500 1000, 0 1000, 0 0))",
                        "POLYGON ((500 0, 1000 0, 1000 1000, 500 1000, 500 0))"), crs = crs)
  land$cover <- c("forest", "shrub")
  fires <- terra::vect(c("POLYGON ((100 100, 300 100, 300 300, 100 300, 100 100))",
                         "POLYGON ((600 600, 900 600, 900 900, 600 900, 600 600))"), crs = crs)
  fires$id <- c("F07", "F12")
  list(land = land, fires = fires, crs = crs)
}

test_that("both layers as polygons", {
  skip_if_not_installed("terra")
  p <- make_polys()
  d <- fire_data_vector(p$land, p$fires, landscape_field = "cover", fire_field = "id",
                        resolution = 100)
  expect_s3_class(d, "fire_data")
  expect_equal(c(d$nrow, d$ncol), c(10, 10))
  expect_equal(d$class_labels, c("forest", "shrub"))
  expect_equal(d$fire_labels, c("F07", "F12"))
  expect_equal(d$fire_sizes, c(4, 9))          # cell centres inside the polygons
  expect_equal(d$observed, c(4, 9))            # fire F07 in forest, F12 in shrub
  expect_equal(d$available, c(50, 50))
  expect_s4_class(d$rasters$fires, "SpatRaster")
})

test_that("raster landscape with polygon fires", {
  skip_if_not_installed("terra")
  p <- make_polys()
  r <- terra::rast(ext = terra::ext(0, 1000, 0, 1000), resolution = 100, crs = p$crs)
  terra::values(r) <- rep(c(rep(1, 5), rep(2, 5)), 10)
  d <- fire_data_vector(r, p$fires, fire_field = "id")
  expect_equal(d$fire_sizes, c(4, 9))
  expect_equal(d$observed, c(4, 9))
})

test_that("cover rule and touches rule", {
  skip_if_not_installed("terra")
  p <- make_polys()
  f <- terra::vect("POLYGON ((120 120, 380 120, 380 380, 120 380, 120 120))", crs = p$crs)
  d_centre <- fire_data_vector(p$land, f, landscape_field = "cover", resolution = 100)
  d_cover  <- fire_data_vector(p$land, f, landscape_field = "cover", resolution = 100,
                               fire_rule = "cover", min_cover = 0.7)
  d_touch  <- fire_data_vector(p$land, f, landscape_field = "cover", resolution = 100,
                               fire_rule = "touches")
  expect_equal(sum(d_centre$fire_sizes), 9)    # 3 x 3 centres inside
  expect_equal(sum(d_cover$fire_sizes), 5)     # corners are only 64% covered
  expect_gte(sum(d_touch$fire_sizes), 9)
})

test_that("overlapping fires, study area and errors", {
  skip_if_not_installed("terra")
  p <- make_polys()
  ov <- terra::vect(c("POLYGON ((100 100, 400 100, 400 400, 100 400, 100 100))",
                      "POLYGON ((300 300, 600 300, 600 600, 300 600, 300 300))"), crs = p$crs)
  expect_message(d <- fire_data_vector(p$land, ov, landscape_field = "cover", resolution = 100),
                 "more than one fire")
  expect_equal(sum(d$fire_sizes), 9 + 9 - 1)

  sa <- terra::vect("POLYGON ((0 0, 1000 0, 1000 500, 0 500, 0 0))", crs = p$crs)
  d_sa <- suppressWarnings(fire_data_vector(p$land, p$fires, landscape_field = "cover",
                                            study_area = sa, resolution = 100))
  expect_equal(sum(d_sa$available), 50)       # only the lower half
  expect_equal(d_sa$nfires, 1)                # F12 lies outside the study area

  expect_error(fire_data_vector(p$land, p$fires, landscape_field = "cover"), "resolution")
  expect_error(fire_data_vector(p$land, p$fires, resolution = 100), "landscape_field")
  expect_error(fire_data(p$land, p$fires), "fire_data_vector")
})
