# Running firesel with the settings of the original C++ program
# (StudyArea_irreg / Project2_t_h2.cpp). Adjust the paths and choices below.

library(firesel)

# ---- inputs (original filename44 and filename) ------------------------------
fires_file     <- "E:/projects/Thanasis_selectivity/data/ascii250/fires_jrc_250.asc"
landscape_file <- "E:/projects/Thanasis_selectivity/data/ascii250/corine2_250.asc"
out_dir        <- "E:/projects/Thanasis_selectivity/data/ascii250/results/jrc"

d <- fire_data(landscape_file, fires_file)   # needs the 'terra' package
d

# ---- the switches at the top of the original code ---------------------------
methods <- c(
  "one_block",          # testoneblock
  "blocks",             # testblocks
  "one_circle",         # testonecircle
  "circles",            # testcircles
  "scott_gradient",     # testscot
  "scott_uniform",      # testscotunif
  "one_walk",           # testonewalk
  "walks",              # testwalks
  "clustered_walks",    # testnikos
  "one_clustered_walk", # testonenikos
  "random_points",      # testrandom
  "shift",              # testshift
  "fractal_holes"       # testfractholes
)

res <- selection_test(
  d,
  methods         = methods,
  iterations      = 100,                    # iterations
  boundary        = "clip",                 # torus = 0 ("torus" = 1; "relocate" = irreg_torus version)
  autocorrelation = FALSE,                  # outputmoran
  lags            = 1:20,                   # original: 1 .. half the shorter side, step lagstep
  neighbourhood   = "queen",                # the original 8-point neighbourhood
  params          = sim_params(clustered_walk_k  = 2,     # syntelesthsnikos
                               scott_min_density = 0.3,   # mindensity
                               scott_density     = 0.4),  # unifdensity
  keep_grids      = 1,                      # numbergrids (testoutput = 1)
  seed            = 1                       # replaces randseed
)

res
plot(res)

# ---- outputs (original filename3, filename5, ascii grids) --------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(summary(res), file.path(out_dir, "corine2_results.csv"), row.names = FALSE)

# simulated counts per iteration and class (original outputalldata = 1)
for (k in names(res$counts))
  write.csv(res$counts[[k]], file.path(out_dir, paste0("values_", sub(":", "_", k), ".csv")),
            row.names = FALSE)

# simulated maps (original testoutput = 1)
if (requireNamespace("terra", quietly = TRUE))
  for (k in names(res$grids))
    for (g in res$grids[[k]])
      terra::writeRaster(g, file.path(out_dir, paste0(names(g), ".tif")), overwrite = TRUE)
