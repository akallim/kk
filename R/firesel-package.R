#' firesel: testing habitat selection by fires under spatial autocorrelation
#'
#' Typical use:
#' \preformatted{
#' d   <- fire_data("landscape.asc", "fires.asc")
#' res <- selection_test(d, methods = c("random_points", "shift", "clustered_walks"),
#'                       iterations = 999, boundary = "relocate",
#'                       autocorrelation = TRUE, seed = 1)
#' res                      # table of observed vs simulated counts per class
#' plot(res)                # boxplots per class
#' plot(res, "autocorrelation")
#' write.csv(summary(res), "results.csv", row.names = FALSE)
#' }
#'
#' @keywords internal
#' @useDynLib firesel, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
