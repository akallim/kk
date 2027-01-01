#' Names of the null models (randomisation methods)
#'
#' \describe{
#'   \item{one_block, blocks}{One square with the total burned area, or one
#'     square per fire with that fire's size, grown ring by ring around a
#'     random seed.}
#'   \item{one_circle, circles}{The same with discs.}
#'   \item{scott_gradient}{Disc grown from a random seed in which each cell
#'     burns with a probability that starts at 1 and decreases by 0.01 per
#'     step (after step 4) down to `scott_min_density`.}
#'   \item{scott_uniform}{As above with constant probability `scott_density`.}
#'   \item{one_walk, walks}{Random walk(s) that burn the cells they visit.}
#'   \item{one_clustered_walk, clustered_walks}{Random walk(s) attracted to
#'     burned cells (the "Nikos walk"); `clustered_walk_k` controls the
#'     attraction: small values give compact fires, large values approach a
#'     random walk.}
#'   \item{random_points}{Burned cells scattered at random (no
#'     autocorrelation).}
#'   \item{shift}{Each observed fire is moved to a random position in one of
#'     8 orientations (rotations/reflections), keeping its exact shape.}
#'   \item{fractal_holes}{Each fire's bounding box is filled and circular
#'     holes are cut until the fire has its observed size.}
#' }
#' @section Cells and polygons:
#' With raster data all models work on cells. With polygon data, blocks and
#' circles are real squares and discs, `shift` moves the real fire polygons
#' (turned by any angle, see [sim_params()]), and `fractal_holes` cuts real
#' circular holes. The Scott clusters, walks and random points are defined step
#' by step, so they build their fires from square patches of side `grain` (see
#' [selection_test()]); the area of each class inside each patch is exact.
#' @return Character vector of method names.
#' @export
firesel_methods <- function() {
  c("one_block", "blocks", "one_circle", "circles", "scott_gradient",
    "scott_uniform", "one_walk", "walks", "one_clustered_walk",
    "clustered_walks", "random_points", "shift", "fractal_holes")
}

#' Parameters of the null models
#'
#' @param clustered_walk_k Attraction parameter of the clustered walk
#'   (original `syntelesthsnikos`): 0 = most clustered, larger values = closer
#'   to a random walk.
#' @param scott_min_density Final burn probability of `scott_gradient`
#'   (original `mindensity`).
#' @param scott_density Burn probability of `scott_uniform` (original
#'   `unifdensity`).
#' @param max_tries Attempts to place a fire (or fragment) before giving up
#'   (`shift`, `fractal_holes`, boundary `"relocate"`). Cells that could not be
#'   placed are reported as a shortfall.
#' @param walk_stuck Steps into no-data cells after which a random walk jumps
#'   to the nearest unburned cell (original 1000).
#' @param clustered_walk_stuck The same for the clustered walk (original 200).
#' @param max_idle_steps Walk steps without burning a new cell after which the
#'   walker jumps anyway (safety limit; not in the original).
#' @param rotation For `shift` with polygon data: `"any"` angle (the default),
#'   `"quarter"` turns only, or `"none"`. With cells, fires always take one of 8
#'   orientations (quarter turns and mirror images).
#' @param reflect For `shift` with polygon data: also use mirror images?
#' @param fit_tolerance Polygon data: fraction of a fire's area that may be left
#'   out when it is placed (`shift`, `fractal_holes`, boundary `"relocate"`), so
#'   that fires can lie across hairline gaps between polygons.
#' @return A list of parameters.
#' @export
sim_params <- function(clustered_walk_k = 2, scott_min_density = 0.3,
                       scott_density = 0.4, max_tries = 1000, walk_stuck = 1000,
                       clustered_walk_stuck = 200, max_idle_steps = 1e6,
                       rotation = c("any", "quarter", "none"), reflect = TRUE,
                       fit_tolerance = 0.001) {
  rotation_set <- !missing(rotation) || !missing(reflect)
  rotation <- match.arg(rotation)
  stopifnot(clustered_walk_k >= 0, scott_min_density > 0, scott_min_density <= 1,
            scott_density > 0, scott_density <= 1, max_tries >= 1,
            is.logical(reflect), fit_tolerance >= 1e-6, fit_tolerance < 1)
  list(clustered_walk_k = clustered_walk_k, scott_min_density = scott_min_density,
       scott_density = scott_density, max_tries = as.integer(max_tries),
       walk_stuck = as.integer(walk_stuck),
       clustered_walk_stuck = as.integer(clustered_walk_stuck),
       max_idle_steps = max_idle_steps, rotation = rotation, reflect = reflect,
       fit_tolerance = fit_tolerance,
       rotation_code = match(rotation, c("any", "quarter", "none")) - 1L,
       rotation_set = rotation_set)
}

#' Monte Carlo test of habitat selection by fires
#'
#' For every chosen null model and boundary treatment, `iterations` random
#' fire patterns with the observed burned area are generated and the burned
#' cells (raster data) or burned area (polygon data) per landscape class are
#' compared with the observed ones.
#'
#' @param data A [fire_data()] object.
#' @param methods Null models to run: `"all"` or any of [firesel_methods()].
#' @param iterations Number of simulated patterns per method.
#' @param boundary One or more of `"clip"` (fires stop at the edge of the grid
#'   and at no-data cells; original `torus = 0`), `"torus"` (the rectangle
#'   wraps around; original `torus = 1`, meant for rectangular study areas)
#'   and `"relocate"` (fire shapes are built freely and the parts falling
#'   outside the study area or on other fires are re-placed elsewhere; the
#'   `StudyArea_irreg_torus` version).
#' @param autocorrelation If `TRUE`, Moran's I and the semivariogram are
#'   computed for the observed pattern and every simulated pattern.
#' @param lags Lags for the autocorrelation, in cells (polygon data: in
#'   multiples of `grain`). Default: 1 to
#'   `min(25, half the shorter grid side)`.
#' @param neighbourhood Which cells are neighbours at lag L:
#'   `"queen"` (the 8 cells at distance L along rows, columns and diagonals;
#'   the original), `"rook"` (4 cells along rows and columns), `"ring"` (all
#'   cells whose distance is within L +/- 0.5; slower), a two-column matrix of
#'   offsets (dx, dy) at lag 1 that are multiplied by L, or a square 0/1
#'   matrix with odd sides marking the neighbours at lag 1 around its centre.
#' @param params Null model parameters, see [sim_params()].
#' @param keep_grids Number of simulated patterns to keep per method (for
#'   maps), as rasters or polygons; original `numbergrids`.
#' @param seed Optional random seed (uses R's generator, see [set.seed()]).
#' @param conf_levels Levels of the simulation envelopes reported.
#' @param alpha Significance level for the `selection` column.
#' @param verbose Print progress.
#' @param grain Polygon data only: side, in map units, of the square patches
#'   used by the Scott, walk and random-point models. It also sets the hole
#'   sizes of `fractal_holes` and the distance between the sampling points for
#'   the autocorrelation. Default: about 2000 patches for the total burned
#'   area. Try a few values to see whether your conclusions depend on it.
#'
#' @details The p-value is two-sided:
#'   \eqn{p = \min(1, 2 (\min(n_\le, n_\ge) + 1) / (N + 1))}, where
#'   \eqn{n_\le} and \eqn{n_\ge} are the numbers of simulations with at most /
#'   at least the observed count and N the number of simulations. (The
#'   original used \eqn{2 \min(n_\le, n_\ge) / N}, which can be 0.)
#'
#' @return An object of class `selection_test`: a list with `summary` (one row
#'   per method, boundary and class), `counts` (simulated burned cells, or areas
#'   for polygon data, per method), `shortfall`, `autocorrelation`, `grids` and
#'   `settings`. For raster data the summary is in cells; if the cell size is
#'   known, the last columns repeat the main results as areas (e.g.
#'   `observed_ha`). For polygon data everything is in the `area_unit` chosen in
#'   [fire_data()].
#' @examples
#' land <- matrix(rep(1:3, each = 400), 30, 40)
#' fires <- matrix(0, 30, 40); fires[5:10, 5:12] <- 1; fires[20:22, 30:35] <- 2
#' d <- fire_data(land, fires)
#' res <- selection_test(d, methods = c("random_points", "shift"),
#'                       iterations = 99, seed = 1)
#' res
#' @export
selection_test <- function(data, methods = "all", iterations = 999,
                           boundary = "clip", autocorrelation = FALSE,
                           lags = NULL, neighbourhood = "queen",
                           params = sim_params(), keep_grids = 0, seed = NULL,
                           conf_levels = c(0.90, 0.95, 0.99), alpha = 0.05,
                           verbose = TRUE, grain = NULL) {
  if (!inherits(data, "fire_data")) stop("'data' must be created with fire_data()")
  methods <- resolve_methods(methods)
  boundary <- resolve_boundary(boundary)
  iterations <- as.integer(iterations)
  if (is.na(iterations) || iterations < 2) stop("'iterations' must be at least 2")
  if (inherits(data, "fire_data_polygons"))
    return(selection_test_polygons(data, methods, iterations, boundary, autocorrelation, lags,
                                   neighbourhood, params, keep_grids, seed, conf_levels, alpha,
                                   verbose, grain))
  check_cell_options(params, grain)
  if (!is.null(seed)) set.seed(seed)
  if ("torus" %in% boundary && any(data$cls < 0))
    message("Note: boundary = \"torus\" wraps the rectangular grid; with an irregular ",
            "study area consider \"relocate\".")
  nb <- resolve_neighbourhood(neighbourhood)
  if (is.null(lags)) lags <- default_lags(data)
  lags <- as.integer(lags)
  if (any(lags < 1)) stop("lags must be positive integers")

  expected <- data$available / sum(data$available) * sum(data$fire_sizes)
  obs_ac <- NULL
  if (autocorrelation) {
    a <- cpp_autocorrelation(data$ncol, data$nrow, data$cls, data$fire_id,
                             lags, nb$dx, nb$dy, nb$ring)
    obs_ac <- data.frame(lag = lags, moran = a$moran, semivariance = a$semivar,
                         pairs = a$npairs)
  }

  summaries <- list(); counts <- list(); short <- list(); sim_ac <- list(); grids <- list()
  for (b in boundary) for (m in methods) {
    key <- paste(m, b, sep = ":")
    if (verbose) message(sprintf("%-20s %-9s %d iterations ...", m, b, iterations), appendLF = FALSE)
    t0 <- Sys.time()
    r <- cpp_run_method(data$ncol, data$nrow, data$cls, data$fire_id, data$nfires,
                        data$nclass, match(m, firesel_methods()) - 1L,
                        match(b, boundary_names()) - 1L, params, iterations,
                        autocorrelation, lags, nb$dx, nb$dy, nb$ring,
                        as.integer(keep_grids))
    if (verbose) message(sprintf(" %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    colnames(r$counts) <- as.character(data$class_labels)
    counts[[key]] <- r$counts
    summaries[[key]] <- summarise_counts(r$counts, data, expected, m, b, conf_levels, alpha)
    deficit <- r$requested - r$placed
    short[[key]] <- data.frame(method = m, boundary = b,
                               runs_short = sum(deficit > 0),
                               mean_shortfall = mean(deficit),
                               max_shortfall = max(deficit),
                               mean_shortfall_pct = 100 * mean(deficit / r$requested))
    if (autocorrelation) {
      colnames(r$moran) <- colnames(r$semivar) <- as.character(lags)
      sim_ac[[key]] <- list(moran = r$moran, semivariance = r$semivar)
    }
    if (keep_grids > 0)
      grids[[key]] <- lapply(seq_along(r$grids), function(i)
        vector_to_grid(r$grids[[i]], data, paste0(m, "_", b, "_", i)))
  }
  shortfall <- do.call(rbind, short); rownames(shortfall) <- NULL
  if (any(shortfall$runs_short > 0)) {
    s <- shortfall[shortfall$runs_short > 0, ]
    warning("Some simulated patterns burned less than the observed area (see $shortfall): ",
            paste0(s$method, "/", s$boundary, collapse = ", "), call. = FALSE)
  }
  summ <- do.call(rbind, summaries); rownames(summ) <- NULL
  if (!is.null(data$cell))
    for (k in c("available", "observed", "expected", "sim_mean"))
      summ[[paste0(k, "_", data$cell$unit)]] <- summ[[k]] * data$cell$area
  structure(list(
    summary = summ, counts = counts, shortfall = shortfall,
    autocorrelation = if (autocorrelation) list(observed = obs_ac, simulated = sim_ac),
    grids = grids,
    settings = list(methods = methods, boundary = boundary, iterations = iterations,
                    params = params, lags = lags, neighbourhood = nb$name,
                    conf_levels = conf_levels, alpha = alpha, seed = seed),
    data = data
  ), class = "selection_test")
}

# --- statistics --------------------------------------------------------------

summarise_counts <- function(counts, data, expected, method, boundary, conf_levels, alpha) {
  N <- nrow(counts)
  out <- lapply(seq_len(ncol(counts)), function(k) {
    s <- counts[, k]
    obs <- data$observed[k]
    n_le <- sum(s <= obs); n_ge <- sum(s >= obs)
    n_le_e <- sum(s <= expected[k]); n_ge_e <- sum(s >= expected[k])
    probs <- as.vector(rbind((1 - conf_levels) / 2, 1 - (1 - conf_levels) / 2))
    q <- stats::quantile(s, probs, names = FALSE, type = 7)
    names(q) <- as.vector(rbind(paste0("lower_", round(100 * conf_levels)),
                                paste0("upper_", round(100 * conf_levels))))
    mu <- mean(s)
    p <- min(1, 2 * (min(n_le, n_ge) + 1) / (N + 1))
    data.frame(
      method = method, boundary = boundary, class = data$class_labels[k],
      available = data$available[k], observed = obs, expected = expected[k],
      sim_mean = mu, sim_sd = stats::sd(s), sim_min = min(s), sim_max = max(s),
      as.list(q),
      n_less = sum(s < obs), n_more = sum(s > obs),
      p_value = p,
      selection = if (p < alpha) (if (obs > mu) "selected" else "avoided") else "ns",
      ratio = if (mu > 0) obs / mu else NA_real_,
      p_null_vs_expected = min(1, 2 * (min(n_le_e, n_ge_e) + 1) / (N + 1)),
      check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# --- argument helpers --------------------------------------------------------

# Options that only exist for polygon data
check_cell_options <- function(params, grain) {
  if (!is.null(grain)) warning("'grain' is only used with polygon data; here it is the cell size", call. = FALSE)
  if (isTRUE(params$rotation_set))
    warning("'rotation' and 'reflect' are only used with polygon data; cells use 8 orientations", call. = FALSE)
}

boundary_names <- function() c("clip", "torus", "relocate")

resolve_methods <- function(methods) {
  if (identical(methods, "all")) return(firesel_methods())
  bad <- setdiff(methods, firesel_methods())
  if (length(bad)) stop("unknown method(s): ", paste(bad, collapse = ", "),
                        ". Choose from: ", paste(firesel_methods(), collapse = ", "))
  unique(methods)
}

resolve_boundary <- function(boundary) {
  bad <- setdiff(boundary, boundary_names())
  if (length(bad)) stop("unknown boundary: ", paste(bad, collapse = ", "),
                        ". Choose from: clip, torus, relocate")
  unique(boundary)
}

default_lags <- function(data) {
  seq_len(max(1L, min(25L, floor(min(data$ncol, data$nrow) / 2) - 1L)))
}

resolve_neighbourhood <- function(nb) {
  if (is.character(nb)) {
    nb <- match.arg(nb, c("queen", "rook", "ring"))
    if (nb == "ring") return(list(dx = 0L, dy = 0L, ring = TRUE, name = "ring"))
    g <- expand.grid(dx = -1:1, dy = -1:1)
    g <- g[!(g$dx == 0 & g$dy == 0), ]
    if (nb == "rook") g <- g[g$dx == 0 | g$dy == 0, ]
    return(list(dx = as.integer(g$dx), dy = as.integer(g$dy), ring = FALSE, name = nb))
  }
  if (is.matrix(nb)) {
    if (nrow(nb) == ncol(nb) && nrow(nb) %% 2 == 1 && all(nb %in% c(0, 1))) {
      h <- (nrow(nb) - 1) / 2
      idx <- which(nb == 1, arr.ind = TRUE)          # row = dy, col = dx
      dx <- as.integer(idx[, 2] - 1 - h); dy <- as.integer(idx[, 1] - 1 - h)
    } else if (ncol(nb) == 2) {
      dx <- as.integer(nb[, 1]); dy <- as.integer(nb[, 2])
    } else stop("a neighbourhood matrix must have two columns (dx, dy) or be a square 0/1 matrix with odd sides")
    keep <- !(dx == 0 & dy == 0)
    if (!any(keep)) stop("the neighbourhood contains no neighbours")
    return(list(dx = dx[keep], dy = dy[keep], ring = FALSE, name = "custom"))
  }
  stop("'neighbourhood' must be \"queen\", \"rook\", \"ring\" or a matrix")
}
