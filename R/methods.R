#' @export
print.selection_test <- function(x, ...) {
  s <- x$settings
  cat("<selection_test>", s$iterations, "iterations;",
      length(s$methods), "method(s);", "boundary:", paste(s$boundary, collapse = ", "), "\n")
  cat("Observed burned cells:", sum(x$data$observed), " in", x$data$nfires, "fires\n\n")
  tab <- x$summary[, c("method", "boundary", "class", "observed", "expected",
                       "sim_mean", "p_value", "selection")]
  tab$expected <- round(tab$expected, 1)
  tab$sim_mean <- round(tab$sim_mean, 1)
  tab$p_value <- signif(tab$p_value, 3)
  if (length(unique(tab$boundary)) == 1) tab$boundary <- NULL
  print(tab, row.names = FALSE)
  if (any(x$shortfall$runs_short > 0)) {
    cat("\nShortfall (simulated patterns that burned less than observed):\n")
    print(x$shortfall[x$shortfall$runs_short > 0, ], row.names = FALSE)
  }
  invisible(x)
}

#' @export
summary.selection_test <- function(object, ...) object$summary

#' @export
as.data.frame.selection_test <- function(x, ...) x$summary

#' Plot a selection test
#'
#' @param x A [selection_test()] result.
#' @param type `"classes"`: simulated counts per class (boxplots) with the
#'   observed count (red) and the proportional expectation (dashed).
#'   `"autocorrelation"`: Moran's I (or the semivariogram) by lag, observed
#'   (red) against the 95\% envelope and median of each null model.
#' @param methods Methods to show (default: all in `x`).
#' @param boundary Boundary to show (default: the first in `x`).
#' @param statistic For `type = "autocorrelation"`: `"moran"` or
#'   `"semivariance"`.
#' @param ... Passed to the plotting functions.
#' @export
plot.selection_test <- function(x, type = c("classes", "autocorrelation"),
                                methods = NULL, boundary = NULL,
                                statistic = c("moran", "semivariance"), ...) {
  type <- match.arg(type); statistic <- match.arg(statistic)
  if (is.null(methods)) methods <- x$settings$methods
  if (is.null(boundary)) boundary <- x$settings$boundary[1]
  keys <- paste(methods, boundary, sep = ":")
  keys <- keys[keys %in% names(x$counts)]
  if (!length(keys)) stop("nothing to plot for these methods/boundary")
  n <- length(keys)
  nc <- ceiling(sqrt(n)); nr <- ceiling(n / nc)
  op <- graphics::par(mfrow = c(nr, nc), mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op))
  d <- x$data
  expected <- d$available / sum(d$available) * sum(d$fire_sizes)
  for (k in keys) {
    m <- sub(":.*", "", k)
    if (type == "classes") {
      cnt <- x$counts[[k]]
      graphics::boxplot(cnt, names = d$class_labels, outline = FALSE,
                        ylim = range(c(cnt, d$observed, expected)),
                        main = m, xlab = "class", ylab = "burned cells", ...)
      graphics::points(seq_along(d$observed), d$observed, pch = 19, col = "red")
      graphics::segments(seq_along(expected) - 0.4, expected,
                         seq_along(expected) + 0.4, expected, lty = 2)
    } else {
      if (is.null(x$autocorrelation)) stop("run selection_test(..., autocorrelation = TRUE)")
      sim <- x$autocorrelation$simulated[[k]][[statistic]]
      obs <- x$autocorrelation$observed[[if (statistic == "moran") "moran" else "semivariance"]]
      lags <- x$settings$lags
      q <- apply(sim, 2, stats::quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE)
      graphics::plot(lags, obs, type = "n", ylim = range(c(q, obs), na.rm = TRUE),
                     main = m, xlab = "lag (cells)",
                     ylab = if (statistic == "moran") "Moran's I" else "semivariance", ...)
      graphics::polygon(c(lags, rev(lags)), c(q[1, ], rev(q[3, ])),
                        col = grDevices::adjustcolor("grey60", 0.4), border = NA)
      graphics::lines(lags, q[2, ], lty = 2)
      graphics::lines(lags, obs, col = "red", lwd = 2)
    }
  }
  invisible(x)
}
