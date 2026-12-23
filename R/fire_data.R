#' Prepare landscape and fire rasters for analysis
#'
#' Reads (or takes) a landscape raster and a fire raster on the same grid and
#' prepares them for [selection_test()] and [simulate_fires()].
#'
#' @param landscape Landscape classes: a file name of any raster format GDAL
#'   reads (e.g. an ESRI ASCII grid `.asc` or a GeoTIFF), a `terra::SpatRaster`,
#'   or a matrix. Cells that are `NA`/NODATA are outside the study area. Class
#'   values may be any numbers (0 is allowed); they are kept as labels.
#' @param fires Fires on the same grid: a file name, `SpatRaster` or matrix.
#' @param fire_type `"id"` (default): each fire has its own value (any
#'   integers). `"binary"`: cells are burned/unburned and individual fires are
#'   identified as connected patches of burned cells.
#' @param unburned Values in `fires` that mean "not burned", in addition to
#'   `NA`/NODATA. Default `0`.
#' @param directions For `fire_type = "binary"`: 8 (cells touching at corners
#'   belong to the same fire) or 4.
#'
#' @details Burned cells that fall outside the study area (NODATA in the
#'   landscape) are dropped with a warning; the original program counted them
#'   in the fire sizes but not in the observed counts.
#'
#' @return An object of class `fire_data`.
#' @examples
#' land <- matrix(rep(1:3, each = 400), 30, 40)
#' fires <- matrix(0, 30, 40); fires[5:10, 5:12] <- 1; fires[20:22, 30:35] <- 2
#' d <- fire_data(land, fires)
#' d
#' @export
fire_data <- function(landscape, fires, fire_type = c("id", "binary"),
                      unburned = 0, directions = 8) {
  fire_type <- match.arg(fire_type)
  land <- as_grid(landscape, "landscape")
  fire <- as_grid(fires, "fires")
  if (land$ncol != fire$ncol || land$nrow != fire$nrow)
    stop("landscape (", land$nrow, " x ", land$ncol, ") and fires (",
         fire$nrow, " x ", fire$ncol, ") do not have the same number of rows and columns")
  if (!is.null(land$rast) && !is.null(fire$rast))
    terra::compareGeom(land$rast, fire$rast, crs = FALSE, ext = TRUE, rowcol = TRUE, res = TRUE)

  # landscape classes -> 0..K-1, outside study area -> -1
  lv <- land$values
  labels <- sort(unique(lv[!is.na(lv)]))
  if (length(labels) == 0) stop("the landscape has no cells inside the study area")
  cls <- match(lv, labels) - 1L
  cls[is.na(cls)] <- -1L

  # fires -> 1..N, unburned -> 0
  fv <- fire$values
  fv[fv %in% unburned] <- NA
  if (fire_type == "binary") {
    burned <- as.integer(!is.na(fv))
    ids <- cpp_label_patches(land$ncol, land$nrow, burned, as.integer(directions))
    fire_labels_all <- seq_len(max(c(0L, ids)))
  } else {
    fire_labels_all <- sort(unique(fv[!is.na(fv)]))
    ids <- match(fv, fire_labels_all)
    ids[is.na(ids)] <- 0L
  }
  outside <- ids > 0 & cls < 0
  if (any(outside)) {
    warning(sum(outside), " burned cells lie outside the study area (NODATA in the ",
            "landscape) and were removed", call. = FALSE)
    ids[outside] <- 0L
  }
  kept <- sort(unique(ids[ids > 0]))
  if (length(kept) == 0) stop("no burned cells inside the study area")
  ids <- match(ids, kept)
  ids[is.na(ids)] <- 0L
  nclass <- length(labels)

  structure(list(
    ncol = land$ncol, nrow = land$nrow,
    cls = as.integer(cls), class_labels = labels, nclass = nclass,
    fire_id = as.integer(ids), nfires = length(kept),
    fire_labels = fire_labels_all[kept],
    fire_sizes = tabulate(ids, nbins = length(kept)),
    available = tabulate(cls[cls >= 0] + 1L, nbins = nclass),
    observed = tabulate(cls[ids > 0] + 1L, nbins = nclass),
    template = land$rast
  ), class = "fire_data")
}

#' @export
print.fire_data <- function(x, ...) {
  cat("<fire_data>", x$nrow, "rows x", x$ncol, "columns\n")
  cat("  study area :", sum(x$available), "cells,", x$nclass, "classes\n")
  cat("  fires      :", x$nfires, "fires,", sum(x$fire_sizes), "burned cells",
      sprintf("(%.2f%% of the study area)\n", 100 * sum(x$fire_sizes) / sum(x$available)))
  cat("  fire sizes : min", min(x$fire_sizes), " median", stats::median(x$fire_sizes),
      " max", max(x$fire_sizes), "\n")
  tab <- data.frame(class = x$class_labels, available = x$available, burned = x$observed)
  print(tab, row.names = FALSE)
  invisible(x)
}

# --- helpers -----------------------------------------------------------------

# Returns list(values (row-wise from the top-left cell), ncol, nrow, rast)
as_grid <- function(x, what) {
  if (inherits(x, c("SpatVector", "sf", "sfc")) ||
      (is.character(x) && length(x) == 1 &&
       tolower(tools::file_ext(x)) %in% vector_extensions))
    stop(what, " is a polygon layer: use fire_data_vector() instead of fire_data()")
  if (is.character(x) || inherits(x, c("SpatRaster", "RasterLayer", "RasterBrick", "RasterStack"))) {
    if (!requireNamespace("terra", quietly = TRUE))
      stop("reading rasters needs the 'terra' package: install.packages(\"terra\")")
    if (is.character(x) && !file.exists(x)) stop("file not found: ", x)
    r <- if (inherits(x, "SpatRaster")) x else terra::rast(x)   # rast(<SpatRaster>) drops the values
    if (terra::nlyr(r) > 1) {
      warning(what, " has ", terra::nlyr(r), " layers; using the first", call. = FALSE)
      r <- r[[1]]
    }
    return(list(values = as.vector(terra::values(r, mat = FALSE)),
                ncol = terra::ncol(r), nrow = terra::nrow(r), rast = r))
  }
  if (is.matrix(x) || is.data.frame(x)) {
    x <- as.matrix(x)
    return(list(values = as.vector(t(x)), ncol = ncol(x), nrow = nrow(x), rast = NULL))
  }
  stop(what, " must be a file name, a terra SpatRaster or a matrix")
}

# Turns a vector of cell values (row-wise) back into a raster or matrix
vector_to_grid <- function(v, data, name = "layer") {
  v[data$cls < 0] <- NA
  if (!is.null(data$template) && requireNamespace("terra", quietly = TRUE)) {
    r <- terra::rast(data$template)
    terra::values(r) <- v
    names(r) <- name
    return(r)
  }
  matrix(v, nrow = data$nrow, ncol = data$ncol, byrow = TRUE)
}
