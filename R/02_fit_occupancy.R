## =============================================================================
## Purpose : Fit single-species occupancy models, compare naive and corrected
##           occupancy, and run a MacKenzie-Bailey goodness-of-fit test.
## Packages: unmarked, data.table
## Run     : Rscript R/02_fit_occupancy.R
##           Optional: NSIM=100 Rscript R/02_fit_occupancy.R
## Inputs  : data/simulated/*.csv from 01_simulate_survey.R
## Outputs : output/model_selection.csv
##           output/species_summary.csv
##           output/gof_bootstrap.csv
##           output/site_estimates.csv
##           output/session_info.txt
## Notes   : The original fits used RPresence. unmarked::occu fits the same
##           single-species model. AICcmodavg::mb.gof.test is another
##           implementation of the MacKenzie-Bailey bootstrap; this script
##           uses mb_chisq() and unmarked::parboot instead.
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

## Several starting values, then keep the lowest negative log-likelihood.
## The first try is BFGS from the default start. Three jittered starts follow.
fit_occu <- function(formula, umf, n_jitter = 3L) {
  fits <- list(tryCatch(
    occu(formula, umf, se = FALSE, control = list(maxit = 2000)),
    error = function(e) NULL
  ))
  if (is.null(fits[[1]])) {
    probe <- tryCatch(
      occu(formula, umf, se = FALSE, control = list(maxit = 1)),
      error = function(e) NULL
    )
    if (is.null(probe)) return(NULL)
    npar <- length(coef(probe))
  } else {
    npar <- length(coef(fits[[1]]))
  }
  set.seed(42)
  for (k in seq_len(n_jitter)) {
    starts <- rnorm(npar, 0, 1)
    fits[[length(fits) + 1L]] <- tryCatch(
      occu(formula, umf, se = FALSE, starts = starts, control = list(maxit = 2000)),
      error = function(e) NULL
    )
  }
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) return(NULL)
  psi_starts <- vapply(fits, mean_psi, numeric(1))
  best <- fits[[which.min(vapply(fits, function(f) f@negLogLike, numeric(1)))]]
  fm <- tryCatch(
    occu(formula, umf, se = TRUE, starts = coef(best), control = list(maxit = 2000)),
    error = function(e) NULL
  )
  if (is.null(fm) || fm@negLogLike > best@negLogLike + 1e-6) fm <- best
  list(fm = fm, psi_starts = psi_starts)
}

nsim_from_env <- function(default = 250L) {
  x <- Sys.getenv("NSIM", unset = "")
  if (!nzchar(x)) return(as.integer(default))
  n <- as.integer(x)
  if (is.na(n) || n < 1L) stop("NSIM must be a positive integer.", call. = FALSE)
  n
}

run_fits <- function() {
  limit_threads()
  need_packages(c("unmarked", "data.table"))
  library(unmarked)
  library(data.table)

  root <- demo_root()
  data_dir <- file.path(root, "data", "simulated")
  out_dir <- file.path(root, "output")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  sites <- fread(file.path(data_dir, "site_covariates.csv"))
  surv <- fread(file.path(data_dir, "survey_covariates.csv"))
  det <- fread(file.path(data_dir, "detections.csv"))
  truth <- fread(file.path(data_dir, "species_truth.csv"))
  sites[, site := as.character(site)]
  surv[, site := as.character(site)]
  det[, site := as.character(site)]
  setorder(sites, site)

  v1 <- surv[survey == 1L][match(sites$site, site), visibility]
  v2 <- surv[survey == 2L][match(sites$site, site), visibility]
  if (anyNA(v1) || anyNA(v2)) stop("Visibility is missing for a site.", call. = FALSE)
  vis_mat <- cbind(v1, v2)

  ## Same candidate set for every species. Names follow the RPresence style
  ## used to store the original model list: psi(covariates)p(covariates).
  model_names <- c(
    "psi(.)p(.)",
    "psi(complexity)p(.)",
    "psi(.)p(visibility)",
    "psi(complexity)p(visibility)"
  )
  nsim <- nsim_from_env(250L)
  min_det <- 5L
  cat(format(Sys.time()), " species", nrow(truth), " nsim", nsim, "\n")

  model_rows <- list()
  summary_rows <- list()
  boot_rows <- list()
  estimate_rows <- list()

  for (i in seq_len(nrow(truth))) {
    sp <- truth[i]
    t0 <- proc.time()
    yy <- det[species == sp$species]
    yy <- yy[match(sites$site, site)]
    if (anyNA(yy$d1) || anyNA(yy$d2)) {
      stop("Detection histories do not match the site list for ", sp$species, call. = FALSE)
    }
    y <- as.matrix(yy[, .(d1, d2)])
    umf <- unmarkedFrameOccu(
      y = y,
      siteCovs = data.frame(complexity = sites$complexity),
      obsCovs = list(visibility = vis_mat)
    )
    psi_true <- invlogit(qlogis(sp$psi0) + sp$psi_slope * sites$complexity)
    p_true <- invlogit(qlogis(sp$p0) + sp$p_slope * vis_mat)

    fits <- vector("list", length(model_names))
    for (m in seq_along(model_names)) {
      fits[[m]] <- fit_occu(parse_model(model_names[m]), umf)
    }
    ok <- !vapply(fits, is.null, logical(1))
    if (!any(ok)) stop("Every model failed for ", sp$species, call. = FALSE)

    rows <- rbindlist(lapply(which(ok), function(m) {
      fm <- fits[[m]]$fm
      sev <- se_vector(fm)
      data.table(
        species = sp$species,
        label = sp$label,
        model = model_names[m],
        npar = length(coef(fm)),
        neg2ll = 2 * fm@negLogLike,
        AIC = unname(fm@AIC),
        mean_psi = mean_psi(fm),
        mean_p = mean_p(fm),
        max_se = if (is.null(sev)) NA_real_ else max(sev),
        max_abs_coef = max(abs(unname(coef(fm)))),
        se_ok = se_is_ok(fm),
        psi_start_min = min(fits[[m]]$psi_starts),
        psi_start_max = max(fits[[m]]$psi_starts),
        boundary = is_boundary_fit(fm, fits[[m]]$psi_starts)
      )
    }))
    rows[, delta_AIC := AIC - min(AIC)]
    w <- exp(-0.5 * rows$delta_AIC)
    rows[, aic_weight := w / sum(w)]
    setorder(rows, AIC, npar, model)
    top_name <- rows$model[1]
    top <- fits[[match(top_name, model_names)]]
    fm <- top$fm
    boundary <- isTRUE(rows$boundary[1])
    se_ok_top <- isTRUE(rows$se_ok[1])

    gof_status <- "not run"
    chisq_obs <- NA_real_
    chisq_mean <- NA_real_
    chisq_median <- NA_real_
    nsim_ok <- NA_integer_
    p_value <- NA_real_
    c_hat <- NA_real_

    ## Skip the bootstrap when the species was seen at fewer than 5 sites
    ## (the reference distribution collapses) or when the fit is on the boundary.
    run_gof <- !boundary && sp$n_detected >= min_det && se_ok_top
    if (!run_gof && sp$n_detected < min_det) {
      gof_status <- "too sparse for GOF (<5 detection sites)"
    } else if (!run_gof && boundary) {
      gof_status <- "not run; estimate is on the boundary"
    } else if (!run_gof) {
      gof_status <- "not run; standard errors are not usable"
    } else {
      cat(format(Sys.time()), " GOF", sp$species, "nsim", nsim, "\n")
      set.seed(2026 + i)
      pb <- tryCatch(
        parboot(fm, statistic = mb_chisq, nsim = nsim, parallel = FALSE),
        error = function(e) e
      )
      ## parallel = FALSE on purpose. These scripts are edited on Windows,
      ## where a forked cluster is not available, and one worker keeps the
      ## bootstrap draws reproducible.
      if (inherits(pb, "error")) {
        gof_status <- paste("parboot error:", conditionMessage(pb))
      } else {
        ts <- pb@t.star[, 1]
        ts <- ts[is.finite(ts)]
        chisq_obs <- unname(pb@t0[1])
        if (!length(ts) || !is.finite(chisq_obs)) {
          gof_status <- "bootstrap statistic was not finite"
        } else {
          chisq_mean <- mean(ts)
          chisq_median <- median(ts)
          nsim_ok <- length(ts)
          p_value <- mean(ts >= chisq_obs)
          c_hat <- chisq_obs / chisq_mean
          gof_status <- "gof done"
          boot_rows[[length(boot_rows) + 1L]] <- data.table(
            species = sp$species, draw = seq_along(ts), chisq = ts
          )
        }
      }
    }

    ## QAIC uses c-hat only when the bootstrap says the model is overdispersed.
    ## QAIC = -2 log L / c-hat + 2(K + 1). The extra parameter is c-hat.
    ## When c-hat is 1 or less, the ranking matches AIC.
    rows[, c_hat := c_hat]
    if (is.finite(c_hat)) {
      chat_use <- if (c_hat > 1) c_hat else 1
      rows[, QAIC := neg2ll / chat_use + 2 * (npar + 1)]
      rows[, delta_QAIC := QAIC - min(QAIC)]
      qw <- exp(-0.5 * rows$delta_QAIC)
      rows[, qaic_weight := qw / sum(qw)]
      qaic_order <- order(rows$QAIC, rows$npar, rows$model)
      qaic_top <- rows$model[qaic_order][1]
      top_changed <- qaic_top != top_name
    } else {
      chat_use <- NA_real_
      rows[, QAIC := NA_real_]
      rows[, delta_QAIC := NA_real_]
      rows[, qaic_weight := NA_real_]
      qaic_top <- NA_character_
      top_changed <- NA
    }

    pp <- getP(fm)
    psi_hat_site <- fitted(fm)[, 1] / pp[, 1]
    if (any(!is.finite(psi_hat_site))) psi_hat_site <- predict(fm, type = "state")$Predicted
    estimate_rows[[i]] <- data.table(
      species = sp$species,
      site = sites$site,
      complexity = sites$complexity,
      visibility_1 = vis_mat[, 1],
      visibility_2 = vis_mat[, 2],
      psi_true = psi_true,
      psi_hat = psi_hat_site,
      p_true_1 = p_true[, 1],
      p_true_2 = p_true[, 2],
      p_hat_1 = pp[, 1],
      p_hat_2 = pp[, 2],
      detected = as.integer(rowSums(y) > 0)
    )

    summary_rows[[i]] <- data.table(
      species = sp$species,
      label = sp$label,
      n_sites = sp$n_sites,
      n_detected = sp$n_detected,
      n_hist_11 = sp$n_hist_11,
      n_hist_single = sp$n_hist_single,
      n_hist_00 = sp$n_hist_00,
      true_mean_psi = sp$mean_psi,
      true_mean_p = sp$mean_p,
      naive_occupancy = sp$naive_occupancy,
      top_aic_model = top_name,
      top_aic = rows$AIC[1],
      mean_psi_hat = rows$mean_psi[1],
      mean_p_hat = rows$mean_p[1],
      error_naive = sp$naive_occupancy - sp$mean_psi,
      error_corrected = rows$mean_psi[1] - sp$mean_psi,
      se_ok = se_ok_top,
      boundary = boundary,
      use_estimate = !boundary && se_ok_top,
      max_se = rows$max_se[1],
      psi_start_min = rows$psi_start_min[1],
      psi_start_max = rows$psi_start_max[1],
      gof_status = gof_status,
      chisq_obs = chisq_obs,
      chisq_sim_mean = chisq_mean,
      chisq_sim_median = chisq_median,
      nsim_ok = nsim_ok,
      p_value = p_value,
      c_hat = c_hat,
      chat_use = chat_use,
      qaic_top_model = qaic_top,
      top_changed = top_changed,
      secs = unname((proc.time() - t0)[3])
    )
    model_rows[[i]] <- rows
    cat(sprintf(
      "%s: naive %.3f corrected %.3f true %.3f top %s boundary %s c-hat %s\n",
      sp$label, sp$naive_occupancy, rows$mean_psi[1], sp$mean_psi, top_name, boundary,
      if (is.finite(c_hat)) sprintf("%.3f", c_hat) else "NA"
    ))
  }

  models <- rbindlist(model_rows, fill = TRUE)
  summary_dt <- rbindlist(summary_rows, fill = TRUE)
  boots <- if (length(boot_rows)) rbindlist(boot_rows) else data.table(species = character(), draw = integer(), chisq = numeric())
  estimates <- rbindlist(estimate_rows)

  fwrite(models, file.path(out_dir, "model_selection.csv"))
  fwrite(summary_dt, file.path(out_dir, "species_summary.csv"))
  fwrite(boots, file.path(out_dir, "gof_bootstrap.csv"))
  fwrite(estimates, file.path(out_dir, "site_estimates.csv"))

  info <- c(
    capture.output(sessionInfo()),
    paste("NSIM", nsim),
    paste("seed", 2026)
  )
  writeLines(info, file.path(out_dir, "session_info.txt"))
  cat(format(Sys.time()), " wrote", out_dir, "\n")
  invisible(summary_dt)
}

run_fits()
