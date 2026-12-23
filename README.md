# firesel

Monte Carlo tests of habitat selection by fires when the burned pattern is
spatially autocorrelated. R port of the Borland C++ programs
`StudyArea_irreg`, `StudyArea_reg_both` and `StudyArea_irreg_torus`.

The observed number of burned cells in each landscape class is compared with
null distributions from 13 randomisation schemes. Each scheme can be run
under one of three boundary treatments, chosen with `boundary`:

- `"clip"`: fires stop at the grid edge (original `torus = 0`).
- `"torus"`: the rectangle wraps around (original `torus = 1`).
- `"relocate"`: fragments that fall outside the study area are re-placed
  elsewhere (the `StudyArea_irreg_torus` version).

Optionally, Moran's I and the semivariogram are computed for the observed
pattern and every simulation, with a user-defined neighbourhood.

## Install

Building the package needs a C++ compiler. On Windows that means
**Rtools**, matching your R version (https://cran.r-project.org/bin/windows/Rtools/).

```r
install.packages(c("remotes", "terra"))   # terra: only needed for raster/shapefile input
remotes::install_github("akallim/kk")
```

## Help

```r
library(firesel)
?firesel            # start here: loading the background and the fires, all arguments
?fire_data          # raster files
?fire_data_vector   # shapefiles and other polygons
?selection_test     # the test
```

For development, unpack the folder and run:

```r
devtools::document("firesel")   # creates the help pages (man/)
devtools::test("firesel")       # runs the tests
devtools::install("firesel")
```

## Use

```r
library(firesel)
d <- fire_data("landscape.asc", "fires.asc")      # ASCII grid, GeoTIFF, SpatRaster or matrix
# or, with shapefiles (either or both layers):
# d <- fire_data_vector("corine.shp", "fires.shp", landscape_field = "CODE_00",
#                       fire_field = "FIRE_ID", resolution = 250)
res <- selection_test(d,
                      methods = c("random_points", "shift", "clustered_walks"),
                      iterations = 999, boundary = "clip",
                      autocorrelation = TRUE, lags = 1:20, neighbourhood = "queen",
                      seed = 1)
res                               # observed vs simulated, p-values, selected/avoided
plot(res)                         # per-class boxplots, observed in red
plot(res, "autocorrelation")      # Moran's I: observed vs null envelopes
summary(res)                      # full table (envelopes, SD, p-values ...)
simulate_fires(d, "shift", n = 3) # maps of random patterns
```

`inst/scripts/run_like_original.R` maps every switch of the original program
to its argument here.

## Differences from the original code

The null-model algorithms are unchanged; the port reproduces the original's
simulated distributions. The following bugs were fixed:

- Counters for available and observed cells are now initialised. In the
  original they relied on fresh memory happening to be zero.
- Seed cells must be unburned, so a cell can no longer be counted twice.
- Random cells (fire seeds, random points, shift positions) are drawn uniformly
  over the whole grid. The original used `rand()/32767.0*(x-1)`, which almost
  never picks the last row or column, so cells along the bottom and right
  edges were under-sampled by every method.
- Loops that could run forever are bounded. When a fire cannot be fully
  placed, the shortfall is reported in `$shortfall`.
- Fractal holes:
  - holes stay inside the fire's box;
  - no out-of-grid indexing;
  - no division by zero for 1-cell-wide fires.
- Moran's I uses the same neighbourhood for observed and simulated patterns.
  In the original, the clustered-walk methods used 3 neighbours instead of 8.
  Each pattern now uses its own mean.
- Fire IDs may be any integers. Unburned cells may be 0 or NODATA, and
  landscape classes may include 0. Burned cells outside the study area are
  dropped with a warning.
- `"relocate"`: each fire is built in its own template, and fragments are
  placed uniformly. The original under-sampled the left and top edges.
- Random numbers come from R's generator, so `seed` makes runs
  reproducible. Results do not match old runs draw for draw.
- The p-value is `2 (min(n<=, n>=) + 1) / (N + 1)`, so it is never 0.
