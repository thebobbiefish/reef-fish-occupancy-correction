## =============================================================================
## Purpose : Simulate a reef-fish occupancy survey.
##           Many sites, two replicate surveys, four fictional species.
##           No real sites, coordinates, or survey records are used.
## Packages: data.table
## Run     : Rscript R/01_simulate_survey.R
## Inputs  : none. The seed and the parameter table below fully specify the data.
## Outputs : data/simulated/site_covariates.csv
##           data/simulated/survey_covariates.csv
##           data/simulated/detections.csv
##           data/simulated/species_truth.csv
## =============================================================================

load_demo_utils <- function() {
  if (exists("need_packages", mode = "function")) return(invisible(TRUE))
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  candidates <- character()
  if (length(f)) {
    candidates <- c(candidates, file.path(dirname(sub("^--file=", "", f[1])), "demo_utils.R"))
  }
  env <- Sys.getenv("DEMO_ROOT", unset = "")
  if (nzchar(env)) candidates <- c(candidates, file.path(env, "R", "demo_utils.R"))
  candidates <- c(candidates, file.path("R", "demo_utils.R"))
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) stop("Could not find R/demo_utils.R. Run this from the repository.", call. = FALSE)
  source(hit[1], local = FALSE)
}

load_demo_utils()

run_simulation <- function() {
  need_packages("data.table")
  library(data.table)
  limit_threads()

  root <- demo_root()
  out_dir <- file.path(root, "data", "simulated")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ## Fixed seed so the committed figures can be rebuilt exactly.
  set.seed(2026)
  n_sites <- 300L

  ## complexity: stand-in for reef structure at a site. Mean 0, sd 1.
  ## visibility: stand-in for how clear the water was on that survey.
  ## Neither variable is a real measurement, and there are no coordinates.
  complexity <- rnorm(n_sites)
  visibility <- matrix(rnorm(n_sites * 2), nrow = n_sites, ncol = 2)
  site_id <- sprintf("site_%03d", seq_len(n_sites))

  ## psi0 and p0 are probabilities at the average covariate (value 0),
  ## not the average across sites. Slopes are on the logit scale.
  ## The very cryptic species is constant and very hard to detect. That is
  ## the case that pushes the occupancy estimate onto the boundary.
  plan <- data.table(
    species = c("easy", "moderate", "cryptic", "very_cryptic"),
    label = c("Easy to see", "Moderately cryptic", "Quite cryptic", "Very cryptic"),
    psi0 = c(0.75, 0.62, 0.55, 0.48),
    psi_slope = c(0.85, 1.05, 0.95, 0),
    p0 = c(0.88, 0.42, 0.30, 0.035),
    p_slope = c(0.40, 0.70, 0.55, 0),
    boundary_case = c(FALSE, FALSE, FALSE, TRUE)
  )

  draw_histories <- function(psi, pmat) {
    z <- rbinom(length(psi), 1L, psi)
    matrix(rbinom(length(pmat), 1L, as.vector(z * pmat)), nrow = length(psi), ncol = 2)
  }

  det_rows <- vector("list", nrow(plan))
  truth_rows <- vector("list", nrow(plan))

  for (i in seq_len(nrow(plan))) {
    sp <- plan[i]
    psi <- invlogit(qlogis(sp$psi0) + sp$psi_slope * complexity)
    pmat <- invlogit(qlogis(sp$p0) + sp$p_slope * visibility)
    y <- draw_histories(psi, pmat)
    tries <- 1L

    ## At very low detection a site is almost never recorded on both surveys.
    ## Keep the first draw, under this seed, that has no "11" history and at
    ## least eight sites with a detection. That is the boundary situation.
    if (isTRUE(sp$boundary_case)) {
      repeat {
        n11 <- sum(rowSums(y) == 2L)
        nd <- sum(rowSums(y) > 0L)
        if (n11 == 0L && nd >= 8L) break
        tries <- tries + 1L
        if (tries > 400L) {
          stop("No very-low-detection draw had zero double detections.", call. = FALSE)
        }
        y <- draw_histories(psi, pmat)
      }
    }

    det_rows[[i]] <- data.table(
      species = sp$species, site = site_id, d1 = y[, 1], d2 = y[, 2]
    )
    truth_rows[[i]] <- data.table(
      species = sp$species,
      label = sp$label,
      psi0 = sp$psi0,
      psi_slope = sp$psi_slope,
      p0 = sp$p0,
      p_slope = sp$p_slope,
      boundary_case = sp$boundary_case,
      mean_psi = mean(psi),
      mean_p = mean(pmat),
      naive_occupancy = mean(rowSums(y) > 0),
      n_sites = n_sites,
      n_detected = sum(rowSums(y) > 0),
      n_hist_11 = sum(rowSums(y) == 2L),
      n_hist_single = sum(rowSums(y) == 1L),
      n_hist_00 = sum(rowSums(y) == 0L),
      draw_tries = tries
    )
    cat(sprintf(
      "%s: mean occupancy %.3f, mean detection %.3f, naive %.3f, detected at %d sites, seen twice at %d\n",
      sp$label, mean(psi), mean(pmat), mean(rowSums(y) > 0),
      sum(rowSums(y) > 0), sum(rowSums(y) == 2L)
    ))
  }

  site_dt <- data.table(site = site_id, complexity = round(complexity, 6))
  surv_dt <- rbind(
    data.table(site = site_id, survey = 1L, visibility = round(visibility[, 1], 6)),
    data.table(site = site_id, survey = 2L, visibility = round(visibility[, 2], 6))
  )
  setorder(surv_dt, site, survey)

  fwrite(site_dt, file.path(out_dir, "site_covariates.csv"))
  fwrite(rbindlist(det_rows), file.path(out_dir, "detections.csv"))
  fwrite(surv_dt, file.path(out_dir, "survey_covariates.csv"))
  fwrite(rbindlist(truth_rows), file.path(out_dir, "species_truth.csv"))
  cat("Wrote simulated data to ", out_dir, "\n", sep = "")
  invisible(rbindlist(truth_rows))
}

run_simulation()
