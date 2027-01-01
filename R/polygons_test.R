# Polygon versions of selection_test(), simulate_fires() and fire_autocorrelation()

selection_test_polygons <- function(data, methods, iterations, boundary, autocorrelation, lags,
                                    neighbourhood, params, keep_grids, seed, conf_levels, alpha,
                                    verbose, grain) {
  if (!is.null(seed)) set.seed(seed)
  if ("torus" %in% boundary && sum(data$available) < 0.999 * data$width * data$height)
    message("Note: boundary = \"torus\" wraps the bounding rectangle; with an irregular ",
            "study area consider \"relocate\".")
  lat <- lattice(data, grain)
  nb <- resolve_neighbourhood(neighbourhood)
  if (is.null(lags)) lags <- default_lags(list(ncol = lat$nc, nrow = lat$nr))
  lags <- as.integer(lags)
  if (any(lags < 1)) stop("lags must be positive integers")
  f <- data$unit_factor
  expected <- data$available / sum(data$available) * sum(data$observed)

  obs_ac <- if (autocorrelation) observed_ac(data, lat, lags, nb)
  summaries <- list(); areas <- list(); short <- list(); sim_ac <- list(); grids <- list()
  for (b in boundary) for (m in methods) {
    key <- paste(m, b, sep = ":")
    if (verbose) message(sprintf("%-20s %-9s %d iterations ...", m, b, iterations), appendLF = FALSE)
    t0 <- Sys.time()
    r <- run_polygons(data, m, b, lat, params, iterations, autocorrelation, lags, nb, keep_grids)
    if (verbose) message(sprintf(" %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    summaries[[key]] <- summarise_areas(r$areas / f, data$observed / f, data$available / f,
                                        expected / f, data$class_labels, m, b, conf_levels, alpha)
    a <- r$areas / f
    colnames(a) <- as.character(data$class_labels)
    areas[[key]] <- a
    deficit <- pmax(0, r$requested - r$placed)
    deficit[deficit <= 1.01 * params$fit_tolerance * r$requested] <- 0
    short[[key]] <- data.frame(method = m, boundary = b, runs_short = sum(deficit > 0),
                               mean_shortfall = mean(deficit) / f, max_shortfall = max(deficit) / f,
                               mean_shortfall_pct = 100 * mean(deficit) / r$requested)
    if (autocorrelation) {
      colnames(r$moran) <- colnames(r$semivar) <- as.character(lags)
      sim_ac[[key]] <- list(moran = r$moran, semivariance = r$semivar)
    }
    if (keep_grids > 0)
      grids[[key]] <- lapply(r$kept, pattern_to_vect, data = data, lat = lat, method = m)
  }
  shortfall <- do.call(rbind, short); rownames(shortfall) <- NULL
  if (any(shortfall$runs_short > 0)) {
    s <- shortfall[shortfall$runs_short > 0, ]
    warning("Some simulated patterns burned less than the observed area (see $shortfall): ",
            paste0(s$method, "/", s$boundary, collapse = ", "), call. = FALSE)
  }
  summ <- do.call(rbind, summaries); rownames(summ) <- NULL
  structure(list(
    summary = summ, counts = areas, shortfall = shortfall,
    autocorrelation = if (autocorrelation) list(observed = obs_ac, simulated = sim_ac),
    grids = grids,
    settings = list(methods = methods, boundary = boundary, iterations = iterations,
                    grain = lat$size, unit = data$unit, params = params, lags = lags,
                    neighbourhood = nb$name, conf_levels = conf_levels, alpha = alpha, seed = seed),
    data = data
  ), class = c("selection_test_polygons", "selection_test"))
}

simulate_polygons <- function(data, method, boundary, n, params, seed, grain) {
  if (!is.null(seed)) set.seed(seed)
  lat <- lattice(data, grain)
  r <- run_polygons(data, method, boundary, lat, params, n, FALSE, 1L, resolve_neighbourhood("queen"), n)
  if (any(r$requested - r$placed > 1.01 * params$fit_tolerance * r$requested))
    warning("some patterns burned less than the observed area", call. = FALSE)
  lapply(r$kept, pattern_to_vect, data = data, lat = lat, method = method)
}

run_polygons <- function(data, method, boundary, lat, params, iterations, ac, lags, nb, keep)
  cpp_poly_simulate(data$land, data$nclass, data$fire, data$fire_sizes, data$width, data$height,
               lat$nc, lat$nr, match(method, firesel_methods()) - 1L,
               match(boundary, boundary_names()) - 1L, params, iterations,
               ac, lags, nb$dx, nb$dy, nb$ring, as.integer(keep))

observed_ac <- function(data, lat, lags, nb) {
  a <- cpp_poly_observed_ac(data$land, data$nclass, data$fire, data$nfires, data$width, data$height,
                       lat$nc, lat$nr, lags, nb$dx, nb$dy, nb$ring)
  data.frame(lag = lags, distance = lags * lat$size, moran = a$moran,
             semivariance = a$semivar, pairs = a$npairs)
}

# The lattice of grains: patch size of the walk, Scott and random-point models
# and spacing of the sampling points for the autocorrelation.
lattice <- function(data, grain) {
  if (is.null(grain)) grain <- signif(sqrt(sum(data$fire_sizes) / 2000), 2)
  if (!is.numeric(grain) || length(grain) != 1 || !is.finite(grain) || grain <= 0)
    stop("'grain' must be one positive number (side of a patch, in map units)")
  nc <- max(1, round(data$width / grain)); nr <- max(1, round(data$height / grain))
  if (nc * nr > 2e7)
    stop("grain = ", grain, " divides the study area into ", format(nc * nr, big.mark = ","),
         " patches; use a larger 'grain'")
  list(nc = as.integer(nc), nr = as.integer(nr), size = grain,
       dx = data$width / nc, dy = data$height / nr)
}

pattern_to_vect <- function(k, data, lat, method) {
  crs <- terra::crs(terra::unwrap(data$layers$landscape))
  n <- nrow(k)
  if (!n) return(terra::vect(type = "polygons", crs = crs))
  id <- k[, 1]
  if (ncol(k) == 7) {            # trapezoids: x1 b1 t1 x2 b2 t2
    x <- rbind(k[, 2], k[, 5], k[, 5], k[, 2]); y <- rbind(k[, 3], k[, 6], k[, 7], k[, 4])
  } else {                       # grains: cell, burned fraction (drawn as a narrower patch)
    x0 <- (k[, 2] %% lat$nc) * lat$dx; y0 <- (k[, 2] %/% lat$nc) * lat$dy
    x1 <- x0 + k[, 3] * lat$dx; y1 <- y0 + lat$dy
    x <- rbind(x0, x1, x1, x0); y <- rbind(y0, y0, y1, y1)
  }
  # Merging many touching pieces leaves hairline gaps where corners do not meet
  # exactly, so coordinates are rounded to 'tol' and the pieces are joined with a
  # tiny closing (out and back by 2 tol). Only maps are affected, not the areas
  # used in the tests.
  tol <- signif(1e-7 * max(data$width, data$height), 1)
  x <- round(x / tol) * tol; y <- round(y / tol) * tol
  ok <- abs(colSums(x * y[c(2, 3, 4, 1), , drop = FALSE] - x[c(2, 3, 4, 1), , drop = FALSE] * y)) / 2 >
    tol * max(data$width, data$height) * 1e-3
  x <- x[, ok, drop = FALSE]; y <- y[, ok, drop = FALSE]; id <- id[ok]; n <- length(id)
  g <- cbind(geom = rep(seq_len(n), each = 4), part = 1,
             x = as.vector(x) + data$origin[1], y = as.vector(y) + data$origin[2])
  v <- terra::vect(g, "polygons", crs = crs, atts = data.frame(fire = id))
  v <- terra::buffer(v, 2 * tol, joinstyle = "mitre")
  v <- terra::aggregate(v, by = "fire", count = FALSE)
  v <- terra::buffer(v, -2 * tol, joinstyle = "mitre")
  v <- repair(v, "pattern")
  terra::crop(v, terra::aggregate(terra::unwrap(data$layers$landscape)))
}

summarise_areas <- function(sim, observed, available, expected, labels, method, boundary,
                            conf_levels, alpha) {
  N <- nrow(sim)
  eps <- 1e-9 * sum(available)                 # ties up to rounding
  pval <- function(s, v) min(1, 2 * (min(sum(s <= v + eps), sum(s >= v - eps)) + 1) / (N + 1))
  out <- lapply(seq_len(ncol(sim)), function(k) {
    s <- sim[, k]; obs <- observed[k]
    probs <- as.vector(rbind((1 - conf_levels) / 2, 1 - (1 - conf_levels) / 2))
    q <- stats::quantile(s, probs, names = FALSE, type = 7)
    names(q) <- as.vector(rbind(paste0("lower_", round(100 * conf_levels)),
                                paste0("upper_", round(100 * conf_levels))))
    mu <- mean(s); p <- pval(s, obs)
    data.frame(
      method = method, boundary = boundary, class = labels[k],
      available = available[k], observed = obs, expected = expected[k],
      sim_mean = mu, sim_sd = stats::sd(s), sim_min = min(s), sim_max = max(s),
      as.list(q), n_less = sum(s < obs - eps), n_more = sum(s > obs + eps),
      p_value = p,
      selection = if (p < alpha) (if (obs > mu) "selected" else "avoided") else "ns",
      ratio = if (mu > 0) obs / mu else NA_real_,
      p_null_vs_expected = pval(s, expected[k]),
      check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# Methods whose fires are built from square patches of side 'grain'
grain_methods <- function() setdiff(firesel_methods(),
  c("one_block", "blocks", "one_circle", "circles", "shift", "fractal_holes"))
