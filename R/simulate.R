#' Simulate random fire patterns
#'
#' Generates random fire patterns with one null model, e.g. to map them and
#' check visually that the null model is sensible.
#'
#' @inheritParams selection_test
#' @param method One of [firesel_methods()].
#' @param boundary One of `"clip"`, `"torus"`, `"relocate"`.
#' @param n Number of patterns.
#' @return A multi-layer `terra::SpatRaster` if the input was a raster,
#'   otherwise a list of matrices. Cell values are the simulated fire number,
#'   0 = unburned, `NA` = outside the study area.
#' @examples
#' land <- matrix(rep(1:3, each = 400), 30, 40)
#' fires <- matrix(0, 30, 40); fires[5:10, 5:12] <- 1; fires[20:22, 30:35] <- 2
#' d <- fire_data(land, fires)
#' sims <- simulate_fires(d, "clustered_walks", n = 2, seed = 3)
#' image(t(sims[[1]][nrow(sims[[1]]):1, ]))
#' @export
simulate_fires <- function(data, method, boundary = "clip", n = 1,
                           params = sim_params(), seed = NULL) {
  if (!inherits(data, "fire_data")) stop("'data' must be created with fire_data()")
  method <- resolve_methods(method)
  if (length(method) != 1) stop("give exactly one method")
  boundary <- resolve_boundary(boundary)
  if (length(boundary) != 1) stop("give exactly one boundary")
  if (!is.null(seed)) set.seed(seed)
  n <- as.integer(n)
  r <- cpp_run_method(data$ncol, data$nrow, data$cls, data$fire_id, data$nfires,
                      data$nclass, match(method, firesel_methods()) - 1L,
                      match(boundary, boundary_names()) - 1L, params, n,
                      FALSE, 1L, 0L, 0L, FALSE, n)
  if (any(r$placed < r$requested))
    warning("some patterns burned less than the observed area", call. = FALSE)
  g <- lapply(seq_len(n), function(i) vector_to_grid(r$grids[[i]], data, paste0(method, "_", i)))
  if (inherits(g[[1]], "SpatRaster")) return(do.call(c, g))
  g
}

#' Moran's I and semivariogram of a burned pattern
#'
#' @inheritParams selection_test
#' @param burned Optional pattern to analyse instead of the observed fires:
#'   a raster, matrix or vector (row-wise) on the same grid; values > 0 (not
#'   `NA`) are burned.
#' @return A data frame with columns `lag`, `moran`, `semivariance` and
#'   `pairs` (number of neighbour pairs used).
#' @export
fire_autocorrelation <- function(data, burned = NULL, lags = NULL,
                                 neighbourhood = "queen") {
  if (!inherits(data, "fire_data")) stop("'data' must be created with fire_data()")
  nb <- resolve_neighbourhood(neighbourhood)
  if (is.null(lags)) lags <- default_lags(data)
  b <- if (is.null(burned)) data$fire_id else {
    v <- if (is.vector(burned)) burned else as_grid(burned, "burned")$values
    if (length(v) != data$ncol * data$nrow) stop("'burned' is not on the same grid")
    as.integer(!is.na(v) & v > 0)
  }
  a <- cpp_autocorrelation(data$ncol, data$nrow, data$cls, as.integer(b),
                           as.integer(lags), nb$dx, nb$dy, nb$ring)
  data.frame(lag = as.integer(lags), moran = a$moran, semivariance = a$semivar,
             pairs = a$npairs)
}
