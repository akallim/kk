#' Example landscape and fires
#'
#' Builds a small synthetic dataset for trying the package: a landscape with
#' four classes inside an irregular (elliptical) study area, and fires that
#' start preferentially in class 4.
#'
#' Starting more often in a class does not guarantee that more of it burns.
#' With the default settings, the largest fire falls mostly in class 1, so
#' class 1 burns more, and class 4 less, than expected from their areas. These
#' differences are significant with `random_points`, which ignores the
#' clustering of burned cells, but not with realistic methods such as `shift`
#' or `clustered_walks`.
#'
#' The polygon version (`as = "polygons"`, `"layers"` or `"shapefiles"`) is a
#' different dataset: four land-cover polygons, and irregular fire perimeters
#' that start more often in shrubland. It needs the `terra` package.
#'
#' @param nrow,ncol Grid size (cells only).
#' @param nfires Number of fires.
#' @param irregular If `TRUE` the study area is an ellipse (cells outside are
#'   `NA`); if `FALSE` it is the whole rectangle.
#' @param preference How many times more likely a fire is to start in class 4
#'   than in another class (1 = no selection); for polygons, in shrubland.
#' @param as `"fire_data"` (ready for [selection_test()]) or `"matrices"`
#'   (a list with the `landscape` and `fires` matrices, as you would read
#'   them from files). For polygons: `"polygons"` (ready for
#'   [selection_test()]), `"layers"` (a list of two `terra::SpatVector`) or
#'   `"shapefiles"` (writes `landscape.shp` and `fires.shp` to `dir` and returns
#'   their names).
#' @param dir Folder for the shapefiles.
#' @param seed Random seed for the example (the global random state is
#'   restored afterwards).
#' @return See `as`.
#' @examples
#' d <- firesel_example()
#' d
#' m <- firesel_example(as = "matrices")
#' image(t(m$landscape[nrow(m$landscape):1, ]), main = "landscape")
#' @export
firesel_example <- function(nrow = 100, ncol = 140, nfires = 30, irregular = TRUE,
                            preference = 4,
                            as = c("fire_data", "matrices", "polygons", "layers", "shapefiles"),
                            seed = 1, dir = tempdir()) {
  as <- match.arg(as)
  if (!is.null(seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      old <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    } else {
      on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  if (as %in% c("polygons", "layers", "shapefiles"))
    return(example_polygons(nfires, irregular, preference, as, dir))
  col <- matrix(rep(seq_len(ncol), each = nrow), nrow, ncol)
  row <- matrix(rep(seq_len(nrow), times = ncol), nrow, ncol)

  # four classes in smooth, wavy bands plus 10% noise
  z <- col / ncol + 0.6 * row / nrow + 0.12 * sin(row / 6) + 0.08 * cos(col / 9)
  land <- matrix(findInterval(z, stats::quantile(z, c(0.25, 0.5, 0.75))) + 1L, nrow, ncol)
  flip <- stats::runif(nrow * ncol) < 0.10
  land[flip] <- sample.int(4L, sum(flip), replace = TRUE)

  if (irregular) {
    inside <- ((col - ncol / 2) / (0.48 * ncol))^2 + ((row - nrow / 2) / (0.47 * nrow))^2 < 1
    land[!inside] <- NA
  }

  # fires: compact, irregular blobs that start more often in class 4
  fires <- matrix(0L, nrow, ncol)
  ok <- which(!is.na(land))
  w <- ifelse(land[ok] == 4, preference, 1)
  radii <- pmax(1, round(stats::rexp(nfires, 1 / 3)))
  for (f in seq_len(nfires)) {
    c0 <- ok[sample.int(length(ok), 1, prob = w)]
    r0 <- row[c0]; k0 <- col[c0]; r <- radii[f]
    rr <- max(1, r0 - r - 1):min(nrow, r0 + r + 1)
    kk <- max(1, k0 - r - 1):min(ncol, k0 + r + 1)
    for (i in rr) for (j in kk) {
      d2 <- (i - r0)^2 + (j - k0)^2
      if (d2 <= r^2 + stats::runif(1, -r, r) && !is.na(land[i, j]) && fires[i, j] == 0L)
        fires[i, j] <- f
    }
  }
  if (as == "matrices") return(list(landscape = land, fires = fires))
  fire_data(land, fires)
}

# Polygon example; the random seed is set by the caller
example_polygons <- function(nfires, irregular, preference, as, dir) {
  if (!requireNamespace("terra", quietly = TRUE))
    stop("the polygon example needs the 'terra' package: install.packages(\"terra\")")
  crs <- "EPSG:2100"                       # Greek Grid, metres
  W <- 14000; H <- 10000
  # four classes in wavy bands
  y <- seq(0, H, by = 100)
  edge <- function(k) W * k / 4 + 900 * sin(y / 1100 + k) - 0.15 * (y - H / 2)
  e <- cbind(0, edge(1), edge(2), edge(3), W)
  ring <- function(x, y) cbind(c(x, x[1]), c(y, y[1]))
  poly <- function(rings, atts) {
    g <- do.call(rbind, lapply(seq_along(rings), function(i) cbind(i, 1, rings[[i]])))
    terra::vect(g, "polygons", crs = crs, atts = atts)
  }
  land <- poly(lapply(1:4, function(k) ring(c(e[, k], rev(e[, k + 1])), c(y, rev(y)))),
               data.frame(cover = c("cropland", "grassland", "shrubland", "forest")))
  if (irregular) {
    t <- seq(0, 2 * pi, length.out = 121)[-121]
    land <- terra::crop(land, poly(list(ring(W / 2 + 0.48 * W * cos(t), H / 2 + 0.47 * H * sin(t))),
                                   data.frame(id = 1)))
  }
  # fires: irregular blobs that start more often in shrubland
  blobs <- list()
  w <- ifelse(land$cover == "shrubland", preference, 1)
  while (length(blobs) < nfires) {
    p <- cbind(stats::runif(1, 0, W), stats::runif(1, 0, H))
    k <- which(terra::relate(land, terra::vect(p, crs = crs), "intersects")[, 1])
    if (!length(k) || stats::runif(1) > w[k[1]] / max(w)) next
    a <- seq(0, 2 * pi, length.out = 41)[-41]
    r <- (100 + stats::rexp(1, 1 / 300)) *
      (1 + 0.25 * sin(2 * a + stats::runif(1, 0, 6)) + 0.15 * sin(5 * a + stats::runif(1, 0, 6)))
    blobs[[length(blobs) + 1]] <- ring(p[1] + r * cos(a), p[2] + r * sin(a))
  }
  fires <- poly(blobs, data.frame(fire_id = seq_len(nfires)))
  fires <- terra::crop(fires, terra::aggregate(land))
  if (as == "layers") return(list(landscape = land, fires = fires))
  if (as == "shapefiles") {
    f <- file.path(dir, c("landscape.shp", "fires.shp"))
    terra::writeVector(land, f[1], overwrite = TRUE)
    terra::writeVector(fires, f[2], overwrite = TRUE)
    return(f)
  }
  suppressMessages(fire_data(land, fires, landscape_field = "cover", fire_field = "fire_id"))
}
