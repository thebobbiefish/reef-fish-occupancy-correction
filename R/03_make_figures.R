## =============================================================================
## Purpose : Figures for the simulated occupancy demo.
##           Colors are blue, orange, black, and gray (color-blind safe).
## Packages: data.table
## Run     : Rscript R/03_make_figures.R
## Inputs  : output/species_summary.csv, output/gof_bootstrap.csv,
##           output/site_estimates.csv
## Outputs : figures/naive_vs_corrected.png
##           figures/covariate_effects.png
##           figures/gof_bootstrap.png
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

COL_RAW <- "#0072B2"
COL_COR <- "#E69F00"
COL_TRU <- "#000000"
COL_GRID <- "#E6E6E6"

open_png <- function(path, width, height) {
  typ <- if (isTRUE(capabilities("cairo"))) "cairo" else "Xlib"
  grDevices::png(path, width = width, height = height, units = "in", res = 180, type = typ)
}

plot_naive_vs_corrected <- function(summary_dt, path) {
  n <- nrow(summary_dt)
  x <- seq_len(n)
  open_png(path, 8.4, 5.3)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = c(5.8, 4.8, 3.5, 1.1), family = "sans", bg = "white")
  plot(
    NA, xlim = c(0.4, n + 0.6), ylim = c(0, 1.18), axes = FALSE, xaxs = "i", yaxs = "i",
    xlab = "", ylab = "Proportion of sites",
    main = "Recorded at a site, versus actually present"
  )
  mtext("Simulated surveys: 300 sites, two surveys each", side = 3, line = 0.3, cex = 0.85, col = "#333333")
  abline(h = seq(0, 1, 0.2), col = COL_GRID, lwd = 1)
  axis(2, at = seq(0, 1, 0.2), las = 1, cex.axis = 0.9)
  axis(1, at = x, labels = FALSE, lwd = 0, lwd.ticks = 0)
  box(col = "#4D4D4D")
  dx <- 0.16
  boundary <- summary_dt$boundary %in% c(TRUE, "TRUE")
  if (any(!boundary)) {
    segments(
      x[!boundary] - dx, summary_dt$naive_occupancy[!boundary],
      x[!boundary], summary_dt$mean_psi_hat[!boundary],
      col = "#BDBDBD", lwd = 1.4
    )
  }
  points(x - dx, summary_dt$naive_occupancy, pch = 16, cex = 1.7, col = COL_RAW)
  points(x + dx, summary_dt$true_mean_psi, pch = 17, cex = 1.55, col = COL_TRU)
  points(x[!boundary], summary_dt$mean_psi_hat[!boundary], pch = 16, cex = 1.7, col = COL_COR)
  if (any(boundary)) {
    points(x[boundary], summary_dt$mean_psi_hat[boundary], pch = 1, cex = 2.1, col = COL_COR, lwd = 2.4)
    text(x[boundary] - 0.02, pmin(summary_dt$mean_psi_hat[boundary] - 0.08, 0.90),
         "boundary", col = "#333333", cex = 0.75, font = 3, adj = 1)
  }
  for (i in seq_len(n)) {
    det <- sprintf("detected on %.0f%%\nof surveys if present", 100 * summary_dt$true_mean_p[i])
    mtext(summary_dt$label[i], side = 1, at = x[i], line = 1.05, cex = 0.82, font = 2)
    mtext(det, side = 1, at = x[i], line = 2.55, cex = 0.68, col = "#333333")
  }
  legend(
    "topleft",
    legend = c(
      "Raw: seen on at least one survey",
      "Corrected for missed detections",
      "True occupancy in the simulation",
      "Boundary estimate: do not use"
    ),
    col = c(COL_RAW, COL_COR, COL_TRU, COL_COR),
    pch = c(16, 16, 17, 1),
    pt.cex = c(1.25, 1.25, 1.2, 1.45),
    pt.lwd = c(1, 1, 1, 2.2),
    bty = "o", box.col = "white", bg = "white",
    cex = 0.8, inset = c(0.01, 0.01)
  )
}

plot_covariates <- function(estimates, path) {
  d <- estimates[species == "moderate"]
  if (!nrow(d)) stop("No site estimates for the moderate species.", call. = FALSE)
  open_png(path, 8.4, 4.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.4, 4.5, 2.6, 1.0), oma = c(0, 0, 1.5, 0), family = "sans", bg = "white")

  o <- order(d$complexity)
  plot(
    d$complexity[o], d$psi_hat[o], type = "l", col = COL_COR, lwd = 2.6,
    ylim = c(0, 1), xlab = "Reef complexity (simulated score)", ylab = "Occupancy",
    main = "Where the species is present", col.main = "#222222"
  )
  lines(d$complexity[o], d$psi_true[o], col = COL_TRU, lwd = 2, lty = 2)
  legend(
    "bottomright",
    legend = c("Fitted model", "Truth in the simulation"),
    col = c(COL_COR, COL_TRU), lty = c(1, 2), lwd = c(2.6, 2), bty = "n", cex = 0.85
  )

  vis <- c(d$visibility_1, d$visibility_2)
  p_hat <- c(d$p_hat_1, d$p_hat_2)
  p_true <- c(d$p_true_1, d$p_true_2)
  o2 <- order(vis)
  plot(
    vis[o2], p_hat[o2], type = "l", col = COL_RAW, lwd = 2.6,
    ylim = c(0, 1), xlab = "Visibility on that survey (simulated score)",
    ylab = "Detection probability",
    main = "Chance a diver records it", col.main = "#222222"
  )
  lines(vis[o2], p_true[o2], col = COL_TRU, lwd = 2, lty = 2)
  legend(
    "bottomright",
    legend = c("Fitted model", "Truth in the simulation"),
    col = c(COL_RAW, COL_TRU), lty = c(1, 2), lwd = c(2.6, 2), bty = "n", cex = 0.85
  )
  mtext("Moderately cryptic species", side = 3, outer = TRUE, cex = 1.05, font = 2)
}

plot_gof <- function(summary_dt, boots, path) {
  open_png(path, 8.4, 4.6)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(5.0, 4.5, 3.0, 1.1), family = "sans", bg = "white")

  ## Histogram for the moderately cryptic species when its test ran;
  ## otherwise the first species that has bootstrap draws.
  focus <- "moderate"
  if (!nrow(boots[species == focus])) {
    focus <- if (nrow(boots)) boots$species[1] else NA_character_
  }
  if (is.na(focus) || !nrow(boots[species == focus])) {
    plot.new()
    text(0.5, 0.5, "Goodness-of-fit bootstrap did not run")
  } else {
    draw <- boots[species == focus, chisq]
    obs <- summary_dt[species == focus, chisq_obs]
    label <- summary_dt[species == focus, label]
    xmax <- max(c(draw, obs), na.rm = TRUE) * 1.08
    hist(
      draw, breaks = 18, col = COL_RAW, border = "white",
      xlim = c(0, xmax), main = paste(label, "species"),
      xlab = "Chi-square statistic", ylab = "Bootstrap data sets",
      col.main = "#222222"
    )
    abline(v = obs, col = COL_COR, lwd = 2.4)
    legend(
      "topright",
      legend = c("Bootstrap values", "Value from the real fit"),
      col = c(COL_RAW, COL_COR), lwd = c(8, 2.4), bty = "n", cex = 0.8
    )
  }

  x <- seq_len(nrow(summary_dt))
  chat <- summary_dt$c_hat
  tested <- is.finite(chat)
  ymax <- max(2.4, max(chat, na.rm = TRUE) * 1.3, na.rm = TRUE)
  if (!is.finite(ymax)) ymax <- 2.4
  plot(
    NA, xlim = c(0.55, nrow(summary_dt) + 0.45), ylim = c(0, ymax), axes = FALSE,
    xlab = "", ylab = "c-hat", main = "Overdispersion check"
  )
  abline(h = 1, lty = 2, lwd = 1.2, col = "#222222")
  axis(2, las = 1, cex.axis = 0.85)
  axis(1, at = x, labels = FALSE)
  box(col = "#4D4D4D")
  short <- c("Easy to see", "Moderately\ncryptic", "Quite cryptic", "Very cryptic")
  if (length(short) != nrow(summary_dt)) short <- summary_dt$label
  mtext(short, side = 1, at = x, line = 1.15, cex = 0.68)
  points(x[tested], chat[tested], pch = 16, cex = 1.7, col = COL_RAW)
  if (any(tested)) {
    text(x[tested], chat[tested] + ymax * 0.06, sprintf("%.2f", chat[tested]), cex = 0.7, col = "#222222")
  }
  if (any(!tested)) {
    points(x[!tested], 0.35, pch = 4, cex = 1.5, col = "#666666", lwd = 2)
    text(x[!tested], 0.58, "not tested", cex = 0.68, col = "#444444")
  }
  mtext("Dashed line: c-hat = 1", side = 1, line = 3.15, cex = 0.72, col = "#333333")
}

make_figures <- function() {
  need_packages("data.table")
  library(data.table)
  root <- demo_root()
  out_dir <- file.path(root, "output")
  fig_dir <- file.path(root, "figures")
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  summary_dt <- fread(file.path(out_dir, "species_summary.csv"))
  boots <- fread(file.path(out_dir, "gof_bootstrap.csv"))
  estimates <- fread(file.path(out_dir, "site_estimates.csv"))
  ## Keep the species in the order they were simulated.
  truth <- fread(file.path(root, "data", "simulated", "species_truth.csv"))
  summary_dt <- summary_dt[match(truth$species, species)]
  estimates <- estimates[species %in% truth$species]

  plot_naive_vs_corrected(summary_dt, file.path(fig_dir, "naive_vs_corrected.png"))
  plot_covariates(estimates, file.path(fig_dir, "covariate_effects.png"))
  plot_gof(summary_dt, boots, file.path(fig_dir, "gof_bootstrap.png"))
  cat("Wrote figures to ", fig_dir, "\n", sep = "")
}

make_figures()
