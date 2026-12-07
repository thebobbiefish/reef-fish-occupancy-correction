## =============================================================================
## Purpose : Rebuild the simulated survey, fit the occupancy models, and
##           write the figures.
## Packages: unmarked, data.table
## Run     : Rscript R/run_demo.R
##           A quicker bootstrap (noisier c-hat): NSIM=50 Rscript R/run_demo.R
## =============================================================================

args <- commandArgs(trailingOnly = FALSE)
f <- grep("^--file=", args, value = TRUE)
root <- if (length(f)) {
  normalizePath(file.path(dirname(sub("^--file=", "", f[1])), ".."), winslash = "/")
} else {
  normalizePath(getwd(), winslash = "/")
}
Sys.setenv(DEMO_ROOT = root)
## One numeric thread. Set before unmarked is loaded.
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

t0 <- proc.time()
source(file.path(root, "R", "01_simulate_survey.R"))
source(file.path(root, "R", "02_fit_occupancy.R"))
source(file.path(root, "R", "03_make_figures.R"))
cat(sprintf("Demo finished in %.1f seconds\n", (proc.time() - t0)[3]))
