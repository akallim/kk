# The polygon approach: exact overlay, nothing is converted to cells

polygons_data <- function(landscape, fires, kind, landscape_field, fire_field, study_area,
                          fire_type, unburned, crs, area_unit) {
  if (!requireNamespace("terra", quietly = TRUE))
    stop("rasters and shapefiles need the 'terra' package: install.packages(\"terra\")")
  if (kind[1] == "raster") {
    land <- raster_to_polygons(landscape, "landscape", NULL)
    landscape_field <- "value"
  } else land <- read_polygons(landscape, "landscape")
  if (kind[2] == "raster") {
    fire <- raster_to_polygons(fires, "fires", unburned)
    fire_field <- "value"
  } else fire <- read_polygons(fires, "fires")
  if (is.null(landscape_field))
    stop("give the attribute with the landscape classes in 'landscape_field'. Available: ",
         paste(names(land), collapse = ", "))
  check_field(land, landscape_field, "the landscape")
  if (!is.null(fire_field)) check_field(fire, fire_field, "the fires")

  # ---- coordinate system ------------------------------------------------------
  if (!is.null(crs)) land <- to_crs(land, crs, "landscape")
  if (nzchar(terra::crs(land)) && terra::is.lonlat(land))
    stop("the landscape is in geographic coordinates (degrees), so areas and shapes ",
         "would be distorted. Give a projected coordinate system, e.g. crs = \"EPSG:2100\"")
  fire <- to_crs(fire, terra::crs(land), "fires")

  # ---- landscape: one (multi)polygon per class ----------------------------------
  val <- terra::values(land)[[landscape_field]]
  if (is.factor(val)) val <- as.character(val)
  if (anyNA(val)) {
    message(sum(is.na(val)), " landscape polygon(s) without a class were left out of the study area")
    land <- land[!is.na(val), ]; val <- val[!is.na(val)]
  }
  labels <- sort(unique(val))
  if (!length(labels)) stop("the landscape has no polygons with a class")
  terra::values(land) <- data.frame(cls = match(val, labels))
  land <- repair(land, "landscape")
  if (!is.null(study_area)) {
    sa <- repair(to_crs(read_polygons(study_area, "study_area"), terra::crs(land), "study area"), "study area")
    land <- terra::crop(land, terra::aggregate(sa))
    if (!nrow(land)) stop("the landscape and the study area do not overlap")
    here <- sort(unique(land$cls))
    labels <- labels[here]; land$cls <- match(land$cls, here)
  }
  land <- terra::aggregate(land, by = "cls", count = FALSE)
  land <- land[order(land$cls), ]
  K <- length(labels)

  # ---- fires: one (multi)polygon per fire, without overlaps ------------------------
  if (is.null(fire_field)) id <- seq_len(nrow(fire)) else {
    id <- terra::values(fire)[[fire_field]]
    if (is.factor(id)) id <- as.character(id)
    if (anyNA(id)) {
      message(sum(is.na(id)), " fire polygon(s) without an ID were dropped")
      fire <- fire[!is.na(id), ]; id <- id[!is.na(id)]
    }
  }
  fire_labels <- sort(unique(id))
  terra::values(fire) <- data.frame(fid = match(id, fire_labels))
  fire <- repair(fire, "fires")
  if (fire_type == "binary") {
    fire <- terra::disagg(terra::aggregate(fire))
    fire_labels <- seq_len(nrow(fire))
    terra::values(fire) <- data.frame(fid = fire_labels)
  } else if (anyDuplicated(fire$fid)) {
    fire <- terra::aggregate(fire, by = "fid", count = FALSE)
  }
  fire <- fire[order(fire$fid), ]
  before <- sum(planar_area(fire))
  if (!extents_overlap(fire, land)) stop("the fires do not overlap the landscape; check the coordinate systems")
  fire <- terra::crop(fire, terra::aggregate(land))
  if (!nrow(fire)) stop("no burned area inside the study area")
  fire <- fire[order(fire$fid), ]
  outside <- 1 - sum(planar_area(fire)) / before
  if (outside > 1e-6)
    warning(sprintf("%.3g%% of the burned area lies outside the study area and was removed",
                    100 * outside), call. = FALSE)
  fire <- remove_overlaps(fire)

  # ---- edges for the C++ engine -------------------------------------------------
  e <- as.vector(terra::ext(land))               # xmin xmax ymin ymax
  x0 <- e[[1]]; y0 <- e[[3]]; w <- e[[2]] - e[[1]]; h <- e[[4]] - e[[3]]
  lg <- edge_matrix(land, land$cls, x0, y0)
  fg <- edge_matrix(fire, seq_len(nrow(fire)), x0, y0)
  o <- cpp_poly_overlay(lg, K, fg, nrow(fire), w, h)
  size <- rowSums(o$burned)
  keep <- size > 1e-9 * sum(size)
  if (!all(keep)) {
    fire <- fire[which(keep), ]
    fg <- edge_matrix(fire, seq_len(nrow(fire)), x0, y0)
    o$burned <- o$burned[keep, , drop = FALSE]; size <- size[keep]
  }
  overlap <- sum(planar_area(land)) - sum(o$available)
  if (overlap > 1e-6 * sum(o$available))
    message(sprintf("Landscape polygons of different classes overlap (%.3g%% of the study area); ",
                    100 * overlap / sum(o$available)),
            "overlaps were given to the class that comes first in sorted order")

  unit <- area_units(land, area_unit)
  structure(list(
    land = lg, fire = fg, width = w, height = h, origin = c(x0, y0),
    nclass = K, class_labels = labels,
    nfires = nrow(fire), fire_labels = fire_labels[fire$fid],
    fire_sizes = size, available = o$available, observed = colSums(o$burned),
    burned_by_fire = o$burned,
    unit = unit$name, unit_factor = unit$factor,
    layers = list(landscape = terra::wrap(land), fires = terra::wrap(fire))
  ), class = c("fire_data_polygons", "fire_data"))
}

#' @export
print.fire_data_polygons <- function(x, ...) {
  u <- x$unit; f <- x$unit_factor
  num <- function(v) format(signif(v, 5), big.mark = ",", trim = TRUE, scientific = FALSE)
  cat("<fire_data> polygons, areas in", u, "\n")
  cat("  study area :", num(sum(x$available) / f), u, "in", x$nclass, "classes\n")
  cat("  fires      :", x$nfires, "fires,", num(sum(x$fire_sizes) / f), u, "burned",
      sprintf("(%.2f%% of the study area)\n", 100 * sum(x$fire_sizes) / sum(x$available)))
  s <- x$fire_sizes / f
  cat("  fire sizes : min", num(min(s)), " median", num(stats::median(s)), " max", num(max(s)), "\n")
  print(data.frame(class = x$class_labels, available = signif(x$available / f, 6),
                   burned = signif(x$observed / f, 6)), row.names = FALSE)
  invisible(x)
}

#' @rdname plot.fire_data
#' @export
plot.fire_data_polygons <- function(x, col = NULL, fire_col = "red3", main = "", ...) {
  land <- terra::unwrap(x$layers$landscape); fire <- terra::unwrap(x$layers$fires)
  land$class <- as.character(x$class_labels)[land$cls]
  if (is.null(col)) col <- grDevices::hcl.colors(x$nclass, "Terrain 2")
  # colours in class order, whatever order terra sorts the labels in
  terra::plot(land, "class", type = "classes", levels = as.character(x$class_labels),
              col = col, border = NA, main = main, ...)
  terra::plot(fire, add = TRUE, col = grDevices::adjustcolor(fire_col, 0.6), border = fire_col)
  invisible(x)
}

# --- helpers -----------------------------------------------------------------

read_polygons <- function(x, what) {
  if (is.character(x) && length(x) == 1) {
    if (!file.exists(x)) stop(what, " file not found: ", x)
    x <- tryCatch(terra::vect(x), error = function(e)
      stop(what, ": cannot read '", x, "' as a polygon layer (", conditionMessage(e),
           "). For rasters use the package 'firesel'.", call. = FALSE))
  } else if (inherits(x, c("sf", "sfc"))) x <- terra::vect(x)
  if (inherits(x, "PackedSpatVector")) x <- terra::unwrap(x)
  if (!inherits(x, "SpatVector"))
    stop(what, " must be a file name (e.g. a shapefile), a terra SpatVector or an sf object")
  if (!nrow(x)) stop(what, " has no features")
  if (terra::geomtype(x) != "polygons") stop(what, " must contain polygons, not ", terra::geomtype(x))
  x
}

raster_to_polygons <- function(x, what, unburned) {
  r <- read_layer(x, what, "raster")$obj
  if (terra::nlyr(r) > 1) {
    warning(what, " has ", terra::nlyr(r), " layers; using the first", call. = FALSE)
    r <- r[[1]]
  }
  v <- terra::values(r, mat = FALSE)
  if (!is.null(unburned)) v[v %in% unburned] <- NA
  if (all(is.na(v))) stop(what, " has no cells with a value")
  r <- terra::rast(r)                         # plain numbers, without categories
  terra::values(r) <- v
  names(r) <- "value"
  terra::as.polygons(r, values = TRUE, aggregate = TRUE)
}

check_field <- function(v, field, what) {
  if (!is.character(field) || length(field) != 1 || !field %in% names(v))
    stop("'", field, "' is not an attribute of ", what, ". Available: ",
         paste(names(v), collapse = ", "), call. = FALSE)
}

to_crs <- function(v, crs, what) {
  if (!nzchar(crs) || !nzchar(terra::crs(v))) {
    if (nzchar(crs) != nzchar(terra::crs(v)))
      warning("the coordinate system of the ", what, " or of the landscape is unknown (no .prj file?); ",
              "assuming that they are the same", call. = FALSE)
    if (nzchar(crs)) terra::crs(v) <- crs
    return(v)
  }
  if (!terra::same.crs(v, crs)) {
    message("Projecting the ", what, " to the coordinate system of the analysis")
    v <- terra::project(v, crs)
  }
  v
}

repair <- function(v, what) {
  bad <- !terra::is.valid(v)
  if (any(bad)) {
    message(sum(bad), " invalid polygon(s) in the ", what, " were repaired")
    v <- terra::makeValid(v)
  }
  v
}

planar_area <- function(v) terra::expanse(v, unit = "m", transform = FALSE)

extents_overlap <- function(a, b) {
  p <- as.vector(terra::ext(a)); q <- as.vector(terra::ext(b))
  p[[1]] < q[[2]] && p[[2]] > q[[1]] && p[[3]] < q[[4]] && p[[4]] > q[[3]]
}

# Where fires overlap, the ground goes to the fire that comes first
remove_overlaps <- function(fire) {
  n <- nrow(fire)
  if (n < 2) return(fire)
  total <- sum(planar_area(fire))
  extra <- total - planar_area(terra::aggregate(fire))
  if (sum(extra) <= 1e-9 * total) return(fire)
  rel <- terra::relate(fire, fire, "intersects")
  parts <- vector("list", n)
  for (i in seq_len(n)) {
    f <- fire[i, ]
    j <- which(rel[i, seq_len(i - 1)])
    if (length(j)) f <- terra::erase(f, terra::aggregate(fire[j, ]))
    parts[[i]] <- f
  }
  parts <- parts[vapply(parts, nrow, 1) > 0]
  message(sprintf("Fires overlap (%.3g%% of the burned area); each overlap was given to the fire with the lowest ID",
                  100 * sum(extra) / (total - sum(extra))))
  do.call(rbind, parts)
}

# Columns: ring, layer (from 0), x, y; coordinates relative to the lower-left corner
edge_matrix <- function(v, layer, x0, y0) {
  g <- terra::geom(v)
  n <- nrow(g)
  new <- c(TRUE, g[-1, "geom"] != g[-n, "geom"] | g[-1, "part"] != g[-n, "part"] |
             g[-1, "hole"] != g[-n, "hole"])
  unname(cbind(cumsum(new), layer[g[, "geom"]] - 1, g[, "x"] - x0, g[, "y"] - y0))
}

area_units <- function(v, area_unit) {
  lu <- if (nzchar(terra::crs(v))) terra::linearUnits(v) else NA
  if (area_unit == "map") return(list(name = "map units^2", factor = 1))
  if (is.na(lu) || lu <= 0) {
    message("The map units are unknown; areas are converted to ", area_unit, " assuming metres")
    lu <- 1
  }
  list(name = area_unit, factor = (if (area_unit == "ha") 1e4 else 1e6) / lu^2)
}
