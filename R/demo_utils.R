## =============================================================================
## Purpose : Shared helpers for the simulated occupancy demo.
## Packages: none (callers load data.table and unmarked)
## =============================================================================

## Repository root. run_demo.R sets DEMO_ROOT. Running a script with Rscript
## also works, because each script lives in R/ and the root is its parent.
demo_root <- function() {
  env <- Sys.getenv("DEMO_ROOT", unset = "")
  if (nzchar(env)) return(normalizePath(env, winslash = "/"))
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f)) {
    script <- sub("^--file=", "", f[1])
    return(normalizePath(file.path(dirname(script), ".."), winslash = "/"))
  }
  normalizePath(getwd(), winslash = "/")
}

need_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Install these R packages first: ", paste(missing, collapse = ", "),
      "\n  install.packages(c(",
      paste(sprintf("\"%s\"", missing), collapse = ", "), "))",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

## Logistic link used by the occupancy model.
invlogit <- function(x) 1 / (1 + exp(-x))

## "psi(complexity)p(visibility)" -> ~visibility ~complexity
## "psi(.)p(.)" -> ~1 ~1
## RPresence writes interacting covariates with " P " between names.
## The original analysis was fitted in RPresence; unmarked uses this formula.
parse_model <- function(m) {
  ps <- sub("^psi\\((.*)\\)p\\(.*\\)$", "\\1", m)
  pp <- sub("^psi\\(.*\\)p\\((.*)\\)$", "\\1", m)
  piece <- function(x) {
    x <- trimws(x)
    if (!nzchar(x) || x == ".") "1" else gsub(" P ", " + ", x, fixed = TRUE)
  }
  as.formula(paste("~", piece(pp), "~", piece(ps)))
}

## MacKenzie & Bailey (2004) chi-square on the four two-survey histories
## 00, 01, 10, and 11. Expected counts are summed over sites, so psi and p
## may depend on covariates. unmarked::fitted() returns psi * p for an
## occupancy model; dividing by p recovers psi without using the Hessian.
mb_chisq <- function(fm) {
  y <- getY(fm@data)
  p <- getP(fm)
  psi <- fitted(fm)[, 1] / p[, 1]
  h <- paste0(y[, 1], y[, 2])
  hs <- c("00", "01", "10", "11")
  ex <- sapply(hs, function(k) {
    a1 <- as.integer(substr(k, 1, 1))
    b1 <- as.integer(substr(k, 2, 2))
    pr <- psi * (p[, 1]^a1 * (1 - p[, 1])^(1 - a1)) *
      (p[, 2]^b1 * (1 - p[, 2])^(1 - b1))
    if (k == "00") pr <- pr + (1 - psi)
    sum(pr)
  })
  ob <- sapply(hs, function(k) sum(h == k))
  if (any(!is.finite(c(psi, p, ex))) || any(ex <= 0)) return(c(chisq = NA_real_))
  c(chisq = sum((ob - ex)^2 / ex))
}

## A fit is usable when every standard error exists and is below 50.
## Larger values mean the Hessian is useless.
se_vector <- function(fm) {
  tryCatch(suppressWarnings(unname(SE(fm))), error = function(e) NULL)
}

se_is_ok <- function(fm) {
  v <- se_vector(fm)
  !is.null(v) && length(v) > 0 && !any(is.na(v)) && all(is.finite(v)) && all(v < 50)
}

## Boundary: the estimate is pressed against 0 or 1, the standard errors
## blow up, or different starting values disagree. Those fits are not
## reported as occupancy.
is_boundary_fit <- function(fm, psi_starts) {
  if (is.null(fm)) return(TRUE)
  coefs <- unname(coef(fm))
  psi_hat <- mean_psi(fm)
  edge <- !is.finite(psi_hat) || psi_hat >= 0.98 || psi_hat <= 0.02
  unstable <- length(psi_starts) >= 2 && diff(range(psi_starts, na.rm = TRUE)) >= 0.25
  !se_is_ok(fm) || edge || isTRUE(unstable) || any(!is.finite(coefs))
}

mean_psi <- function(fm) {
  pp <- getP(fm)
  psi <- fitted(fm)[, 1] / pp[, 1]
  if (any(!is.finite(psi))) psi <- predict(fm, type = "state")$Predicted
  mean(psi)
}

mean_p <- function(fm) mean(getP(fm))

## Keep one thread. The bootstrap is already a loop, and these scripts are
## run on a Windows laptop as well as on a server.
limit_threads <- function() {
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  if (requireNamespace("data.table", quietly = TRUE)) data.table::setDTthreads(1)
}
