# Habitat selection by fires from two shapefiles. Change the paths and names.
library(firesel)

landscape_file <- "C:/mydata/corine.shp"     # keep the .dbf, .shx and .prj next to it
fires_file     <- "C:/mydata/fires.shp"
out_dir        <- "C:/mydata/results"

d <- fire_data(landscape_file, fires_file,
               landscape_field = "CODE",     # attribute with the class
               fire_field      = "FIRE_ID")  # attribute identifying each fire
d          # check the number of fires, the classes and the areas
plot(d)

res <- selection_test(
  d,
  methods         = c("random_points", "shift", "clustered_walks"),  # or "all"
  iterations      = 999,
  boundary        = "clip",       # "relocate", or "torus" for a rectangular area
  grain           = NULL,         # patch side in map units for walks, Scott, random points
  autocorrelation = TRUE,
  keep_grids   = 1,
  seed            = 1
)
res
plot(res)
plot(res, "autocorrelation")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(summary(res), file.path(out_dir, "results.csv"), row.names = FALSE)
for (k in names(res$grids))
  terra::writeVector(res$grids[[k]][[1]], overwrite = TRUE,
                     file.path(out_dir, paste0("simulated_", sub(":", "_", k), ".shp")))
