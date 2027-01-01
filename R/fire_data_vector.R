#' Convert polygon layers to cells
#'
#' Always uses the cell approach: polygon layers are rasterised onto a common
#' grid. [fire_data()] does the same when one layer is a raster and the other a
#' shapefile, or when a `resolution` is given, so this function is only needed
#' for its extra options (`landscape_touches`, `write_rasters`) and for scripts
#' written for version 0.1.0. To analyse two shapefiles without converting them
#' to cells, use [fire_data()]. Requires the `terra` package.
#'
#' @param landscape Landscape: a polygon layer (file name of a shapefile,
#'   GeoPackage, GeoJSON ..., a `terra::SpatVector` or an `sf` object) or a
#'   raster (file name or `SpatRaster`).
#' @param fires Fires: a polygon layer or a raster, as for `landscape`.
#' @param landscape_field For a polygon landscape: the attribute holding the
#'   class (numbers or text, e.g. a CORINE code or a land-cover name).
#' @param fire_field For polygon fires: the attribute identifying each fire
#'   (e.g. a fire ID). Polygons with the same value form one fire. If `NULL`
#'   (default) every polygon (feature) is a separate fire.
#' @param resolution Cell size, in map units of the landscape layer (e.g.
#'   metres), when both layers are polygons and no `template` is given. A
#'   single number or `c(x, y)`.
#' @param template Optional raster (file name or `SpatRaster`) defining the
#'   grid (extent, resolution, coordinate system). Overrides the grid of any
#'   raster input, which is then resampled (nearest neighbour).
#' @param study_area Optional polygon layer delimiting the study area. Cells
#'   outside it are excluded (set to NODATA). With polygon inputs, the grid
#'   extent is taken from the study area.
#' @param fire_rule When does a fire polygon burn a cell?
#'   `"centre"` (default): when the polygon contains the cell centre.
#'   `"touches"`: when the polygon touches the cell at all (makes fires larger).
#'   `"cover"`: when at least `min_cover` of the cell's area is burned.
#' @param min_cover For `fire_rule = "cover"`: minimum burned fraction of a
#'   cell (default 0.5).
#' @param landscape_touches For a polygon landscape, use `touches = TRUE` in
#'   rasterisation (default `FALSE`: a cell gets the class of the polygon that
#'   contains its centre).
#' @param fire_type,unburned,directions,area_unit,cell_size As in [fire_data()]. With
#'   `fire_type = "binary"` the fire polygons are treated as one burned area,
#'   and fires are identified afterwards as connected patches of cells.
#' @param write_rasters Optional: a folder, or two file names (landscape, fires),
#'   to save the rasterised layers as GeoTIFF so you can inspect them in a GIS.
#'
#' @details
#' **Grid.** The grid is taken, in this order of priority, from `template`,
#' from the landscape if it is a raster, from the fires if they are a raster,
#' or else built from the extent of `study_area` (or of the landscape
#' polygons) with cell size `resolution`.
#'
#' **Coordinate systems.** Polygon layers are projected to the coordinate
#' system of the grid when they differ.
#'
#' **Overlapping fires.** A cell belongs to only one fire. Where fire polygons
#' overlap, the cell goes to the fire with the lowest ID (or the first feature)
#' and a message reports how many cells were affected. Overlapping polygons of
#' the *same* fire are no problem.
#'
#' **Text attributes.** Text classes or fire IDs are kept as labels and appear
#' in the results instead of numeric codes.
#'
#' @return A [fire_data()] object, with an extra element `rasters` holding the
#'   landscape and fire rasters that were used.
#' @examples
#' \dontrun{
#' # both layers as shapefiles, 250 m cells
#' d <- fire_data_vector("corine_2000.shp", "fire_perimeters_2007.shp",
#'                       landscape_field = "CODE_00", fire_field = "FIRE_ID",
#'                       resolution = 250)
#'
#' # landscape raster, fires as shapefile (rasterised on the landscape grid)
#' d <- fire_data_vector("corine2_250.asc", "fires_2007.shp", fire_rule = "cover")
#'
#' # landscape polygons, fires raster; study area from a separate polygon
#' d <- fire_data_vector("natura2000.shp", "fires_jrc_250.asc",
#'                       landscape_field = "SITETYPE", study_area = "attica.shp",
#'                       write_rasters = "rasterised")
#' }
#' @export
fire_data_vector <- function(landscape, fires,
                             landscape_field = NULL, fire_field = NULL,
                             resolution = NULL, template = NULL, study_area = NULL,
                             fire_rule = c("centre", "touches", "cover"),
                             min_cover = 0.5, landscape_touches = FALSE,
                             fire_type = c("id", "binary"), unburned = 0,
                             directions = 8, write_rasters = NULL,
                             area_unit = c("ha", "km2", "map"), cell_size = NULL) {
  cells_from_layers(landscape, fires, landscape_field, fire_field, resolution, template,
                    study_area, match.arg(fire_rule), min_cover, landscape_touches,
                    match.arg(fire_type), unburned, directions, write_rasters,
                    match.arg(area_unit), cell_size)
}

cells_from_layers <- function(landscape, fires, landscape_field, fire_field, resolution, template,
                              study_area, fire_rule, min_cover, landscape_touches, fire_type,
                              unburned, directions, write_rasters, area_unit, cell_size) {
  if (!requireNamespace("terra", quietly = TRUE))
    stop("rasters and shapefiles need the 'terra' package: install.packages(\"terra\")")
  if (min_cover <= 0 || min_cover > 1) stop("'min_cover' must be in (0, 1]")

  L <- read_layer(landscape, "landscape")
  Fi <- read_layer(fires, "fires")
  SA <- if (!is.null(study_area)) read_layer(study_area, "study_area") else NULL
  if (!is.null(SA) && SA$type != "vector") stop("'study_area' must be a polygon layer")

  # ---- the grid -------------------------------------------------------------
  grid <- if (!is.null(template)) {
    terra::rast(read_layer(template, "template", want = "raster")$obj)
  } else if (L$type == "raster") {
    terra::rast(L$obj)
  } else if (Fi$type == "raster") {
    terra::rast(Fi$obj)
  } else {
    if (is.null(resolution))
      stop("both layers are polygons: give the cell size with 'resolution' ",
           "(map units, e.g. 250 for 250 m), or a 'template' raster")
    ext_from <- if (!is.null(SA)) SA$obj else L$obj
    terra::rast(ext = terra::ext(ext_from), resolution = resolution,
                crs = terra::crs(L$obj))
  }
  gcrs <- terra::crs(grid)

  to_grid_crs <- function(v, what) {
    vcrs <- terra::crs(v)
    if (nzchar(gcrs) && nzchar(vcrs) && !terra::same.crs(v, grid)) {
      message("Projecting ", what, " to the coordinate system of the grid")
      v <- terra::project(v, gcrs)
    }
    v
  }
  check_overlap <- function(v, what) {
    e1 <- terra::ext(v); e2 <- terra::ext(grid)
    if (e1$xmin > e2$xmax || e1$xmax < e2$xmin || e1$ymin > e2$ymax || e1$ymax < e2$ymin)
      stop(what, " does not overlap the grid; check the coordinate systems")
  }
  to_grid_raster <- function(r, what) {
    if (!terra::compareGeom(r, grid, crs = FALSE, stopOnError = FALSE)) {
      message("Resampling ", what, " to the grid (nearest neighbour)")
      if (nzchar(gcrs) && nzchar(terra::crs(r)) && !terra::same.crs(r, grid))
        r <- terra::project(r, grid, method = "near")
      else r <- terra::resample(r, grid, method = "near")
    }
    r
  }

  # ---- landscape ------------------------------------------------------------
  class_lev <- NULL
  if (L$type == "vector") {
    v <- to_grid_crs(L$obj, "the landscape"); check_overlap(v, "The landscape")
    if (is.null(landscape_field))
      stop("give the attribute with the landscape classes in 'landscape_field'. Available: ",
           paste(names(v), collapse = ", "))
    if (!landscape_field %in% names(v))
      stop("'", landscape_field, "' is not an attribute of the landscape. Available: ",
           paste(names(v), collapse = ", "))
    val <- as.data.frame(v)[[landscape_field]]
    if (is.numeric(val)) {
      v$firesel_class <- val
    } else {
      class_lev <- sort(unique(as.character(val[!is.na(val)])))
      v$firesel_class <- match(as.character(val), class_lev)
    }
    land_r <- terra::rasterize(v, grid, field = "firesel_class",
                               touches = landscape_touches)
  } else {
    land_r <- to_grid_raster(L$obj, "the landscape")
    if (terra::nlyr(land_r) > 1) land_r <- land_r[[1]]
  }
  if (!is.null(SA)) {
    sa <- to_grid_crs(SA$obj, "the study area")
    sa_r <- terra::rasterize(sa, grid, field = 1)
    land_r <- terra::mask(land_r, sa_r)
  }
  names(land_r) <- "landscape"

  # ---- fires ----------------------------------------------------------------
  fire_lev <- NULL
  if (Fi$type == "vector") {
    v <- to_grid_crs(Fi$obj, "the fires"); check_overlap(v, "The fires")
    touches <- fire_rule != "centre"
    if (fire_type == "binary") {
      fire_r <- terra::rasterize(v, grid, field = 1, touches = touches)
    } else {
      if (is.null(fire_field)) {
        v$firesel_fire <- seq_len(nrow(v))
      } else {
        if (!fire_field %in% names(v))
          stop("'", fire_field, "' is not an attribute of the fires. Available: ",
               paste(names(v), collapse = ", "))
        val <- as.data.frame(v)[[fire_field]]
        fire_lev <- sort(unique(val[!is.na(val)]))
        v$firesel_fire <- match(val, fire_lev)
        v <- v[!is.na(v$firesel_fire), ]
      }
      fire_r <- terra::rasterize(v, grid, field = "firesel_fire", fun = "min",
                                 touches = touches)
      # cells claimed by more than one fire
      if (nrow(v) > 1) {
        n_ov <- tryCatch({
          n_by_fire <- terra::rasterize(terra::aggregate(v, by = "firesel_fire"), grid,
                                        fun = "count", touches = touches)
          sum(terra::values(n_by_fire, mat = FALSE) > 1, na.rm = TRUE)
        }, error = function(e) 0)
        if (n_ov > 0)
          message(n_ov, " cells are covered by more than one fire; each was given ",
                  "to the fire with the lowest ID")
      }
    }
    if (fire_rule == "cover") {
      dissolved <- tryCatch(terra::aggregate(v), error = function(e) v)
      cov <- terra::rasterize(dissolved, grid, cover = TRUE)
      cv <- terra::values(cov, mat = FALSE)
      fv <- terra::values(fire_r, mat = FALSE)
      fv[is.na(cv) | cv < min_cover] <- NA
      terra::values(fire_r) <- fv
    }
  } else {
    fire_r <- to_grid_raster(Fi$obj, "the fires")
    if (terra::nlyr(fire_r) > 1) fire_r <- fire_r[[1]]
  }
  names(fire_r) <- "fires"

  # ---- optional output of the rasters --------------------------------------
  if (!is.null(write_rasters)) {
    files <- if (length(write_rasters) == 2) write_rasters else {
      dir.create(write_rasters, showWarnings = FALSE, recursive = TRUE)
      file.path(write_rasters, c("landscape.tif", "fires.tif"))
    }
    terra::writeRaster(land_r, files[1], overwrite = TRUE)
    terra::writeRaster(fire_r, files[2], overwrite = TRUE)
    message("Rasters written to ", paste(files, collapse = " and "))
  }

  d <- cells_from_grids(land_r, fire_r, fire_type, unburned, directions, area_unit, cell_size)
  if (Fi$type == "vector" && fire_type == "id") {
    n_all <- length(unique(v$firesel_fire))
    if (d$nfires < n_all)
      message(n_all - d$nfires, " of ", n_all, " fires were lost: no cell in the study area was given to them ",
              "(too small for the cell size, outside the study area, or under another fire). ",
              "Use smaller cells, fire_rule = \"touches\", or approach = \"polygons\" to keep small fires.")
  }
  if (!is.null(class_lev)) d$class_labels <- class_lev[d$class_labels]
  if (!is.null(fire_lev) && fire_type == "id") d$fire_labels <- fire_lev[d$fire_labels]
  d$rasters <- list(landscape = land_r, fires = fire_r)
  d
}

# --- helpers -----------------------------------------------------------------

vector_extensions <- c("shp", "gpkg", "geojson", "json", "kml", "kmz", "gml",
                       "sqlite", "fgb", "tab", "mif", "gdb", "dxf", "csv")

is_vector_file <- function(x) tolower(tools::file_ext(sub("/+$", "", x))) %in% vector_extensions

# Returns list(type = "vector" | "raster", obj = SpatVector | SpatRaster)
read_layer <- function(x, what, want = NULL) {
  if (inherits(x, "SpatVector")) return(list(type = "vector", obj = x))
  if (inherits(x, c("sf", "sfc"))) return(list(type = "vector", obj = terra::vect(x)))
  if (inherits(x, "SpatRaster")) return(list(type = "raster", obj = x))
  if (inherits(x, c("RasterLayer", "RasterBrick", "RasterStack")))
    return(list(type = "raster", obj = terra::rast(x)))
  if (is.character(x) && length(x) == 1) {
    if (!file.exists(x)) stop(what, " file not found: ", x)
    is_vec <- is_vector_file(x)
    if (!is.null(want)) is_vec <- want == "vector"
    if (is_vec) return(list(type = "vector", obj = terra::vect(x)))
    return(list(type = "raster", obj = terra::rast(x)))
  }
  if (is.matrix(x)) stop(what, ": a matrix has no coordinates; use fire_data() when both inputs are matrices")
  stop(what, " must be a file name, a terra SpatVector/SpatRaster or an sf object")
}
