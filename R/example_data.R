#' Example landscape and fires
#'
#' Builds a small synthetic dataset for trying the package: a landscape with
#' four classes inside an irregular (elliptical) study area, and fires that
#' start preferentially in class 4, so that class 4 should come out as
#' "selected".
#'
#' @param nrow,ncol Grid size.
#' @param nfires Number of fires.
#' @param irregular If `TRUE` the study area is an ellipse (cells outside are
#'   `NA`); if `FALSE` it is the whole rectangle.
#' @param preference How many times more likely a fire is to start in class 4
#'   than in another class (1 = no selection).
#' @param as `"fire_data"` (ready for [selection_test()]) or `"matrices"`
#'   (a list with the `landscape` and `fires` matrices, as you would read
#'   them from files).
#' @param seed Random seed for the example (the global random state is
#'   restored afterwards).
#' @return A [fire_data()] object or a list of two matrices.
#' @examples
#' d <- firesel_example()
#' d
#' m <- firesel_example(as = "matrices")
#' image(t(m$landscape[nrow(m$landscape):1, ]), main = "landscape")
#' @export
firesel_example <- function(nrow = 100, ncol = 140, nfires = 30, irregular = TRUE,
                            preference = 4, as = c("fire_data", "matrices"),
                            seed = 1) {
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
