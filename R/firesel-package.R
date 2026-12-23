#' firesel: do fires select or avoid landscape classes?
#'
#' `firesel` compares the number of burned cells in each class of a background
#' map (land cover, distance zones, protection status ...) with what random
#' fires would give, taking into account that burned cells are clustered.
#'
#' You need two layers: the **background** (called `landscape` in the
#' functions) and the **fires**. The work is done in three steps:
#'
#' 1. load both layers with [fire_data()] (rasters) or [fire_data_vector()]
#'    (shapefiles and other polygons);
#' 2. run the test with [selection_test()];
#' 3. look at the result with `print()`, `summary()` and `plot()`.
#'
#' To try the package without any files, use [firesel_example()].
#'
#' @section Which loading function to use:
#'
#' | background | fires | function |
#' |---|---|---|
#' | raster | raster, same grid | [fire_data()] |
#' | raster | raster, different grid | [fire_data_vector()] |
#' | raster | polygons | [fire_data_vector()] |
#' | polygons | raster | [fire_data_vector()] |
#' | polygons | polygons | [fire_data_vector()], with `resolution` or `template` |
#' | matrix | matrix | [fire_data()] |
#'
#' Reading files needs the `terra` package: `install.packages("terra")`.
#' Rasters can be ESRI ASCII grids (`.asc`), GeoTIFF (`.tif`) or any other
#' raster format that `terra` reads. Polygons can be shapefiles (`.shp`),
#' GeoPackage (`.gpkg`), GeoJSON and similar. For a shapefile, give the name of
#' the `.shp` file and keep its companion files (`.dbf`, `.shx`, `.prj`) in the
#' same folder.
#'
#' On Windows, write paths with forward slashes, as in
#' `"C:/mydata/landcover.asc"`. Single backslashes do not work in R.
#'
#' @section Loading the background:
#' Give it as the first argument, `landscape`.
#'
#' * **Raster:** each cell holds the number of its class. Cells outside the
#'   study area must be NODATA (`NA`). Zero counts as a class, so do not use 0
#'   to mean "outside the study area".
#' * **Polygons:** name the attribute (column) that holds the class in
#'   `landscape_field`. It can be numeric or text. If you leave it out, the
#'   error message lists the available attributes.
#' * **Study area:** with [fire_data_vector()], a polygon layer given as
#'   `study_area` limits the analysis to the area inside it.
#'
#' @section Loading the fires:
#' Give them as the second argument, `fires`.
#'
#' * **Raster with a different number for each fire:** use the default,
#'   `fire_type = "id"`. Unburned cells should be 0 or NODATA. If another value
#'   means "not burned", add it, for example `unburned = c(0, -9999)`.
#' * **Raster with only burned/unburned (for example 1 and 0):** use
#'   `fire_type = "binary"`. Each connected patch of burned cells then becomes
#'   one fire. With the default `"id"`, all cells with value 1 would be treated
#'   as a single fire.
#' * **Polygons:** name the attribute that identifies each fire in
#'   `fire_field`. Polygons with the same value form one fire. Without
#'   `fire_field`, every polygon is a separate fire. `fire_rule` sets when a
#'   polygon burns a cell.
#'
#' Burned cells outside the study area are removed, with a warning.
#'
#' @section Check what was loaded:
#' Print the loaded data before running the test. It shows the size of the
#' grid, the number of fires, and the available and burned cells per class. An
#' unexpected number of fires usually means that `fire_type` or `fire_field`
#' is wrong. An unexpected class usually means that the area outside the study
#' area is not NODATA.
#'
#' @section Arguments for loading data:
#'
#' | argument | default | meaning |
#' |---|---|---|
#' | `landscape` | | the background: file name, `terra` object or matrix |
#' | `fires` | | the fires: file name, `terra` object or matrix |
#' | `fire_type` | `"id"` | `"id"`: each fire has its own value; `"binary"`: burned/unburned only |
#' | `unburned` | `0` | value(s) in a fire raster that mean "not burned", besides NODATA |
#' | `directions` | `8` | for `"binary"`: do cells that touch only at a corner belong to the same fire (8) or not (4)? |
#'
#' [fire_data_vector()] also has:
#'
#' | argument | default | meaning |
#' |---|---|---|
#' | `landscape_field` | | attribute with the class; required for a polygon background |
#' | `fire_field` | `NULL` | attribute identifying each fire |
#' | `resolution` | `NULL` | cell size in map units (e.g. 250 for 250 m); required when both layers are polygons and there is no `template` |
#' | `template` | `NULL` | raster whose grid is used for both layers |
#' | `study_area` | `NULL` | polygon layer delimiting the study area |
#' | `fire_rule` | `"centre"` | a fire polygon burns a cell if it contains the cell centre (`"centre"`), touches the cell (`"touches"`) or covers at least `min_cover` of it (`"cover"`) |
#' | `min_cover` | `0.5` | minimum burned fraction for `fire_rule = "cover"` |
#' | `landscape_touches` | `FALSE` | if `TRUE`, background polygons claim every cell they touch |
#' | `write_rasters` | `NULL` | folder, or two file names, where the rasterised layers are saved |
#'
#' @section Arguments for the test:
#' These are the arguments of [selection_test()]:
#'
#' | argument | default | meaning |
#' |---|---|---|
#' | `data` | | the result of [fire_data()] or [fire_data_vector()] |
#' | `methods` | `"all"` | how random fires are made; see [firesel_methods()] |
#' | `iterations` | `999` | number of random patterns per method |
#' | `boundary` | `"clip"` | at the edge, fires stop (`"clip"`), wrap around a rectangular area (`"torus"`), or have their outside parts placed elsewhere (`"relocate"`) |
#' | `autocorrelation` | `FALSE` | also compute Moran's I and the semivariogram? |
#' | `lags` | `NULL` | distances, in cells, for the autocorrelation; `NULL` chooses them automatically |
#' | `neighbourhood` | `"queen"` | neighbours for the autocorrelation: `"queen"`, `"rook"`, `"ring"` or a matrix |
#' | `params` | `sim_params()` | settings of the random fires; see [sim_params()] |
#' | `keep_grids` | `0` | number of random patterns to keep as maps, per method |
#' | `seed` | `NULL` | a number that makes the run reproducible |
#' | `conf_levels` | `c(0.90, 0.95, 0.99)` | simulation envelopes to report |
#' | `alpha` | `0.05` | significance level for "selected" and "avoided" |
#' | `verbose` | `TRUE` | print progress? |
#'
#' @section Reading the result:
#' For each class, `selection` is `"selected"` (burned more than in the random
#' patterns), `"avoided"` (burned less) or `"ns"` (not significant).
#' `summary()` returns the full table, which can be saved with [write.csv()].
#'
#' @seealso [fire_data()], [fire_data_vector()], [selection_test()],
#'   [plot.selection_test()], [simulate_fires()], [fire_autocorrelation()]
#'
#' @examples
#' # --- Without files ---------------------------------------------------
#' d <- firesel_example()
#' d
#' res <- selection_test(d, methods = c("random_points", "shift"),
#'                       iterations = 99, seed = 1)
#' res
#' plot(res)
#'
#' # --- Raster files ----------------------------------------------------
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   # write two example files; with your own data, start at fire_data()
#'   m <- firesel_example(as = "matrices")
#'   background_file <- tempfile(fileext = ".tif")
#'   fires_file <- tempfile(fileext = ".tif")
#'   terra::writeRaster(terra::rast(m$landscape), background_file)
#'   terra::writeRaster(terra::rast(m$fires), fires_file)
#'
#'   d <- fire_data(background_file, fires_file)
#'   print(d)
#' }
#'
#' \dontrun{
#' # --- Your own files --------------------------------------------------
#' # two rasters, each fire with its own number
#' d <- fire_data("C:/mydata/landcover.asc", "C:/mydata/fires.asc")
#'
#' # fire raster with only 1 = burned, 0 = unburned
#' d <- fire_data("C:/mydata/landcover.asc", "C:/mydata/burned.asc",
#'                fire_type = "binary")
#'
#' # raster background, fires as a shapefile
#' d <- fire_data_vector("C:/mydata/landcover.asc", "C:/mydata/fires.shp",
#'                       fire_field = "FIRE_ID")
#'
#' # both as shapefiles, 250 m cells
#' d <- fire_data_vector("C:/mydata/landcover.shp", "C:/mydata/fires.shp",
#'                       landscape_field = "CODE", fire_field = "FIRE_ID",
#'                       resolution = 250)
#'
#' res <- selection_test(d, iterations = 999, seed = 1)
#' write.csv(summary(res), "results.csv", row.names = FALSE)
#' }
#' @useDynLib firesel, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
