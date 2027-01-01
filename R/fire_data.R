#' Load the landscape and the fires
#'
#' Prepares a landscape (background) layer and a fire layer for
#' [selection_test()] and [simulate_fires()]. Each layer can be a raster, a
#' shapefile (or other polygon layer) or a matrix; the type is recognised
#' automatically and decides how the data are analysed.
#'
#' | landscape | fires | approach chosen by `"auto"` |
#' |---|---|---|
#' | raster or matrix | raster or matrix | cells |
#' | polygons | polygons | polygons (exact areas) |
#' | raster | polygons | cells: the fires are converted to the landscape grid |
#' | polygons | raster | cells: the landscape is converted to the fire grid |
#'
#' @param landscape Landscape classes: a file name (raster such as `.asc` or
#'   `.tif`; polygons such as `.shp` or `.gpkg`), a `terra` `SpatRaster` or
#'   `SpatVector`, an `sf` object, or a matrix. In a raster, `NA`/NODATA cells
#'   are outside the study area and every other value, including 0, is a class.
#'   Polygons together form the study area; gaps between them are outside it.
#' @param fires Fires, in any of the same forms.
#' @param fire_type `"id"` (default): each fire has its own value (raster), or
#'   is given by `fire_field` (polygons). `"binary"`: the layer only says
#'   burned/unburned, and fires are identified as connected burned patches.
#' @param unburned Values in a fire raster that mean "not burned", in addition
#'   to `NA`/NODATA. Default `0`.
#' @param directions For `fire_type = "binary"` with cells: 8 (cells touching
#'   at corners belong to the same fire) or 4. Polygon patches that touch only
#'   at a corner are always separate fires.
#' @param landscape_field For a polygon landscape: the attribute with the class
#'   (numbers or text). Required.
#' @param fire_field For polygon fires: the attribute identifying each fire.
#'   Polygons with the same value form one fire. `NULL` (default): every
#'   polygon is a separate fire.
#' @param approach `"auto"` (default, see the table), `"cells"` or
#'   `"polygons"`. With `"polygons"`, raster layers are turned into polygons
#'   along their cell edges, so that fire perimeters in the other layer keep
#'   their true shape.
#' @param study_area Optional polygon layer; everything outside it is excluded.
#' @param resolution,template Only for converting polygons to cells: the cell
#'   size in map units, or a raster whose grid is used. Giving one of them with
#'   two polygon layers selects the cell approach.
#' @param fire_rule,min_cover Only for converting fire polygons to cells: which
#'   cells burn; see [fire_data_vector()].
#' @param crs Polygon approach: projected coordinate system for the analysis,
#'   e.g. `"EPSG:2100"`. Default: that of the landscape. Needed when the
#'   landscape is in degrees.
#' @param area_unit Unit of areas: `"ha"` (default), `"km2"` or `"map"`
#'   (squared map units; for cells, no areas are added to the cell counts).
#' @param cell_size Side of a cell in metres (one number, or width and height).
#'   Only needed to get areas for matrices or for rasters whose cell size is
#'   missing or wrong.
#'
#' @details
#' **Cells.** Results are numbers of cells; areas are added when the cell size
#' is known. Two rasters on different grids are aligned to the landscape
#' (nearest neighbour), with a message. Rasters without a coordinate system
#' (e.g. `.asc` without `.prj`) are assumed to be in metres.
#'
#' **Polygons.** Nothing is converted to cells: areas come from exact polygon
#' overlay. Fires are projected to the coordinate system of the landscape when
#' they differ, and invalid polygons are repaired. Where fires overlap, the
#' ground goes to the fire with the lowest ID; where landscape classes overlap,
#' to the class that comes first in sorted order. Messages report all of these.
#'
#' **Both.** Burned ground outside the study area is removed with a warning.
#'
#' @return An object of class `fire_data`; for the polygon approach also of
#'   class `fire_data_polygons`.
#' @examples
#' # matrices
#' land <- matrix(rep(1:3, each = 400), 30, 40)
#' fires <- matrix(0, 30, 40); fires[5:10, 5:12] <- 1; fires[20:22, 30:35] <- 2
#' d <- fire_data(land, fires, cell_size = 250)
#' d
#'
#' # shapefiles: write two example files and read them back
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   shp <- firesel_example(as = "shapefiles")
#'   d <- fire_data(shp[1], shp[2], landscape_field = "cover", fire_field = "fire_id")
#'   print(d)
#'   plot(d)
#' }
#'
#' \dontrun{
#' d <- fire_data("landcover.asc", "fires.asc")                # two rasters
#' d <- fire_data("corine.shp", "fires.shp",                   # two shapefiles
#'                landscape_field = "CODE", fire_field = "FIRE_ID")
#' d <- fire_data("landcover.tif", "fires.shp")                # mixed: cells
#' d <- fire_data("landcover.tif", "fires.shp", approach = "polygons")
#' }
#' @export
fire_data <- function(landscape, fires, fire_type = c("id", "binary"),
                      unburned = 0, directions = 8,
                      landscape_field = NULL, fire_field = NULL,
                      approach = c("auto", "cells", "polygons"),
                      study_area = NULL, resolution = NULL, template = NULL,
                      fire_rule = c("centre", "touches", "cover"), min_cover = 0.5,
                      crs = NULL, area_unit = c("ha", "km2", "map"), cell_size = NULL) {
  fire_type <- match.arg(fire_type)
  approach <- match.arg(approach)
  fire_rule <- match.arg(fire_rule)
  area_unit <- match.arg(area_unit)
  kind <- c(layer_kind(landscape, "landscape"), layer_kind(fires, "fires"))
  need_grid <- !is.null(resolution) || !is.null(template)
  if (approach == "auto") {
    approach <- if (all(kind == "polygons") && !need_grid) "polygons" else "cells"
    if (all(kind == "polygons") && need_grid)
      message("'resolution' or 'template' was given: the polygons are converted to cells. ",
              "Leave it out to analyse the polygons themselves.")
  }
  if (approach == "polygons") {
    if (any(kind == "matrix")) stop("a matrix has no coordinates; the polygon approach needs rasters or polygons")
    if (need_grid) warning("'resolution' and 'template' are not used by the polygon approach", call. = FALSE)
    return(polygons_data(landscape, fires, kind, landscape_field, fire_field, study_area,
                         fire_type, unburned, crs, area_unit))
  }
  if (!is.null(crs))
    warning("'crs' is only used by the polygon approach; for cells, the grid sets the coordinate system",
            call. = FALSE)
  if (any(kind == "matrix") && (any(kind == "polygons") || need_grid || !is.null(study_area)))
    stop("a matrix has no coordinates and can only be combined with another matrix or a raster ",
         "on the same grid")
  simple <- !any(kind == "polygons") && !need_grid && is.null(study_area)
  if (simple && all(kind == "raster")) {
    landscape <- read_layer(landscape, "landscape", "raster")$obj
    fires <- read_layer(fires, "fires", "raster")$obj
    simple <- isTRUE(terra::compareGeom(landscape, fires, crs = FALSE, stopOnError = FALSE, messages = FALSE))
  }
  if (simple)
    return(cells_from_grids(landscape, fires, fire_type, unburned, directions, area_unit, cell_size))
  cells_from_layers(landscape, fires, landscape_field, fire_field, resolution, template, study_area,
                    fire_rule, min_cover, FALSE, fire_type, unburned, directions, NULL,
                    area_unit, cell_size)
}

# The cell approach: both layers as grids
cells_from_grids <- function(landscape, fires, fire_type, unburned, directions,
                             area_unit = "ha", cell_size = NULL) {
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
  big <- which.max(tabulate(ids, nbins = length(kept)))
  share <- sum(ids == big) / sum(cls >= 0)
  if (share > 0.5)
    warning(sprintf("one fire (ID %s) covers %.0f%% of the study area. If this value means \"not burned\", ",
                    format(fire_labels_all[kept][big]), 100 * share),
            "give it in 'unburned'; if the layer only says burned/unburned, use fire_type = \"binary\"",
            call. = FALSE)

  structure(list(
    ncol = land$ncol, nrow = land$nrow,
    cls = as.integer(cls), class_labels = labels, nclass = nclass,
    fire_id = as.integer(ids), nfires = length(kept),
    fire_labels = fire_labels_all[kept],
    fire_sizes = tabulate(ids, nbins = length(kept)),
    available = tabulate(cls[cls >= 0] + 1L, nbins = nclass),
    observed = tabulate(cls[ids > 0] + 1L, nbins = nclass),
    template = land$rast,
    cell = cell_unit(land$rast, cell_size, area_unit)
  ), class = "fire_data")
}

#' @export
print.fire_data <- function(x, ...) {
  cat("<fire_data>", x$nrow, "rows x", x$ncol, "columns\n")
  if (!is.null(x$cell))
    cat("  cell       :", format(x$cell$area, digits = 6), x$cell$unit, "\n")
  cat("  study area :", sum(x$available), "cells,", x$nclass, "classes\n")
  cat("  fires      :", x$nfires, "fires,", sum(x$fire_sizes), "burned cells",
      sprintf("(%.2f%% of the study area)\n", 100 * sum(x$fire_sizes) / sum(x$available)))
  cat("  fire sizes : min", min(x$fire_sizes), " median", stats::median(x$fire_sizes),
      " max", max(x$fire_sizes), "\n")
  tab <- data.frame(class = x$class_labels, available = x$available, burned = x$observed)
  if (!is.null(x$cell))
    tab[[paste0("burned_", x$cell$unit)]] <- signif(x$observed * x$cell$area, 6)
  print(tab, row.names = FALSE)
  invisible(x)
}

#' Plot the landscape and the fires
#'
#' @param x A [fire_data()] object.
#' @param col Colours of the classes.
#' @param fire_col Colour of the fires.
#' @param main Title.
#' @param ... Passed to the plotting function.
#' @export
plot.fire_data <- function(x, col = NULL, fire_col = "red3", main = "", ...) {
  if (is.null(col)) col <- grDevices::hcl.colors(x$nclass, "Terrain 2")
  show <- function(v) { m <- matrix(v, x$nrow, x$ncol, byrow = TRUE); t(m[x$nrow:1, , drop = FALSE]) }
  cls <- x$cls; cls[cls < 0] <- NA
  graphics::image(seq_len(x$ncol), seq_len(x$nrow), show(cls), col = col,
                  zlim = c(-0.5, x$nclass - 0.5), asp = 1, axes = FALSE, xlab = "", ylab = "",
                  main = main, ...)
  graphics::image(seq_len(x$ncol), seq_len(x$nrow), show(ifelse(x$fire_id > 0, 1, NA)),
                  col = grDevices::adjustcolor(fire_col, 0.7), add = TRUE)
  graphics::legend("bottomleft", legend = x$class_labels, fill = col, bty = "n", cex = 0.8)
  invisible(x)
}

# --- helpers -----------------------------------------------------------------

# Returns list(values (row-wise from the top-left cell), ncol, nrow, rast)
as_grid <- function(x, what) {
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

# "matrix", "raster" or "polygons"
layer_kind <- function(x, what) {
  if (inherits(x, c("SpatVector", "PackedSpatVector", "sf", "sfc"))) return("polygons")
  if (inherits(x, c("SpatRaster", "RasterLayer", "RasterBrick", "RasterStack"))) return("raster")
  if (is.matrix(x) || is.data.frame(x)) return("matrix")
  if (is.character(x) && length(x) == 1) {
    if (!file.exists(x)) stop(what, " file not found: ", x, call. = FALSE)
    if (!requireNamespace("terra", quietly = TRUE))
      stop("reading rasters and shapefiles needs the 'terra' package: install.packages(\"terra\")",
           call. = FALSE)
    return(if (is_vector_file(x)) "polygons" else "raster")
  }
  stop(what, " must be a file name, a terra or sf object, or a matrix", call. = FALSE)
}

# Area of a cell in the chosen unit, or NULL if it is unknown
cell_unit <- function(r, cell_size, area_unit) {
  if (area_unit == "map") return(NULL)
  div <- if (area_unit == "ha") 1e4 else 1e6
  if (!is.null(cell_size)) {
    if (!is.numeric(cell_size) || !length(cell_size) %in% 1:2 || any(cell_size <= 0))
      stop("'cell_size' must be one or two positive numbers (metres)")
    return(list(area = prod(rep_len(cell_size, 2)) / div, unit = area_unit))
  }
  if (is.null(r)) return(NULL)
  lu <- 1
  if (nzchar(terra::crs(r))) {
    if (terra::is.lonlat(r)) return(NULL)      # cells differ in size
    lu <- terra::linearUnits(r)
    if (is.na(lu) || lu <= 0) lu <- 1
  } else {
    e <- as.vector(terra::ext(r))
    plain <- all(terra::res(r) == 1) && e[[1]] == 0 && e[[3]] == 0      # made from a matrix
    degrees <- all(abs(e[1:2]) <= 360) && all(abs(e[3:4]) <= 90)
    if (plain || degrees) return(NULL)
    message("The raster has no coordinate system; its cell size (",
            paste(unique(format(terra::res(r), digits = 6)), collapse = " x "), ") is taken to be in metres")
  }
  list(area = prod(terra::res(r)) * lu^2 / div, unit = area_unit)
}
