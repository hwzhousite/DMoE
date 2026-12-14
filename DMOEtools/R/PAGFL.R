##############################################################################
#  PAGFL.R  (auto-converted from src/PAGFL.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# **New baseline** (not in `weekly/2026July5/2_baseline.R`). Wraps
# `PAGFL::fuse_time()` (Haimerl, Smeekes & Wilms 2025, arXiv:2503.23165), which
# penalises pairwise differences of unit-level B-spline coefficients so that
# units with the same time-varying coefficient path fuse into one group. Groups
# are time-invariant. By default the `lambda` in the grid whose number of
# groups is closest to the true K is used (the package IC is optional).

# Interface: `fit_pagfl(Y, X, Z, K, ...)`, same output fields as the other
# baselines. Depends on `utils_baseline.Rmd` (`.prep_combined()`,
# `.canonicalise_components()`); `load_methods("PAGFL")` loads both.

# Notes on the mapping to our model:

# - `fuse_time()` estimates individual fixed effects (it demeans `y` and `x`
#   within unit). Our DGP has none, so this costs some efficiency but no bias.
# - `K` is not an input of `fuse_time()`. The estimated number of groups
#   `K_hat` is returned as `K_hat`. For the trajectory metrics, which need
#   exactly `K` rows, `Gamma_hat` keeps the `K` largest groups when `K_hat > K`
#   and repeats the largest groups when `K_hat < K`. Unit-level coefficients
#   (`beta_hat_arr`) always use each unit's own estimated group.
# - Tuning. The adaptive weights are `||pi_i - pi_j||^(-kappa)` of noisy
#   unit-level spline fits, so on our DGP (x around 1 with sd 0.1, which the
#   within-unit demeaning makes nearly collinear) they are tiny and the penalty
#   only starts fusing at `lambda` of about 1e5: on a crossing data set
#   (n = 100, m = 40, p = 3) `lambda` up to 1e4 left 100 singleton groups,
#   1e5 gave the 2 true groups exactly, and 1e6 fused everything. The default
#   grid is therefore 6 log-spaced values from 5e4 to 1e6 (`max_iter = 2000`
#   ADMM iterations each, to bound run time). With the package IC
#   (`select = "IC"`) a crossing data set with exchange 0.1 was fused into a
#   single group, so by default (`select = "K"`) each `lambda` is fitted and the
#   one whose number of groups is closest to the true `K` is kept, which matches
#   how the other baselines are given `K`. The
#   package default `tol_convergence = 1e-10` did not converge within 20 000
#   ADMM iterations, so it is relaxed to 1e-5.
# - Package installation: `install.packages("PAGFL")` (needs a C++ toolchain).

# ==== fit_pagfl =============================================================

#' fit_pagfl
#'
#' See the comments above this function in the source file
#' (\code{R/PAGFL.R}) for the algorithm description.
#'
#' @param Y See source (default in usage).
#' @param X See source (default in usage).
#' @param Z See source (default in usage).
#' @param K See source (default in usage).
#' @param lambda See source (default in usage).
#' @param select See source (default in usage).
#' @param M_knots See source (default in usage).
#' @param d See source (default in usage).
#' @param min_group_frac See source (default in usage).
#' @param max_iter See source (default in usage).
#' @param tol_convergence See source (default in usage).
#' @param parallel See source (default in usage).
#' @export
fit_pagfl <- function(Y, X, Z = NULL, K = 2L,
                      lambda   = exp(seq(log(5e4), log(1e6), length.out = 6)),
                      select   = c("K", "IC"),
                      M_knots  = NULL,
                      d        = 3L,
                      min_group_frac = 0.05,
                      max_iter = 2000L,
                      tol_convergence = 1e-5,
                      parallel = FALSE) {
  if (!requireNamespace("PAGFL", quietly = TRUE))
    stop("fit_pagfl: package 'PAGFL' is required")
  select <- match.arg(select)
  n <- nrow(Y); m <- ncol(Y)
  prep <- .prep_combined(Y, X, Z)
  XZ <- prep$XZ; p_x <- prep$p_x; p <- dim(XZ)[3]

  # Long panel with unit / time indices; incomplete rows dropped
  df <- data.frame(i = rep(seq_len(n), times = m), t = rep(seq_len(m), each = n),
                   y = as.vector(Y))
  xn <- paste0("x", seq_len(p))
  for (j in seq_len(p)) df[[xn[j]]] <- as.vector(XZ[, , j])
  df <- df[stats::complete.cases(df), ]
  fmla <- stats::as.formula(paste("y ~", paste(xn, collapse = " + "), "- 1"))

  args <- list(formula = fmla, data = df, index = c("i", "t"),
               lambda = lambda, d = d, min_group_frac = min_group_frac,
               max_iter = max_iter, tol_convergence = tol_convergence,
               verbose = FALSE, parallel = parallel)
  if (!is.null(M_knots)) args$M <- M_knots

  t0  <- proc.time()[["elapsed"]]
  if (select == "IC" || length(lambda) == 1L) {
    fit <- do.call(PAGFL::fuse_time, args)
  } else {
    # Like the other baselines, use the true K: fit each lambda and keep the
    # one whose estimated number of groups is closest to K (ties: lower IC).
    fits <- lapply(lambda, function(l) tryCatch(
      do.call(PAGFL::fuse_time, utils::modifyList(args, list(lambda = l))),
      error = function(e) NULL))
    fits <- Filter(Negate(is.null), fits)
    if (!length(fits)) stop("fit_pagfl: fuse_time failed for every lambda")
    kd <- vapply(fits, function(f) abs(f$groups$n_groups - K), 0)
    ic <- vapply(fits, function(f) as.numeric(f$IC$IC), 0)
    fit <- fits[[order(kd, ic)[1L]]]
  }
  t1  <- proc.time()[["elapsed"]]

  # coefficients$tv: T x (p or p+1) x K_hat; drop an intercept column if any
  tv <- fit$coefficients$tv
  if (length(dim(tv)) == 2L) tv <- array(tv, c(dim(tv), 1L),
                                         dimnames = c(dimnames(tv), list(NULL)))
  keep <- match(xn, dimnames(tv)[[2]])
  if (anyNA(keep)) keep <- utils::tail(seq_len(dim(tv)[2]), p)
  tv <- tv[, keep, , drop = FALSE]
  K_hat <- dim(tv)[3]
  T_fit <- dim(tv)[1]

  grp_raw <- as.integer(fit$groups$groups)
  units   <- sort(unique(df$i))
  sg_all  <- rep(NA_integer_, n); sg_all[units] <- grp_raw[seq_along(units)]

  G_all <- array(NA_real_, c(K_hat, m, p_x))      # K_hat x m x p_x
  for (k in seq_len(K_hat)) G_all[k, seq_len(T_fit), ] <- tv[, seq_len(p_x), k]

  # Unit-level coefficient paths from each unit's own group
  beta_hat_arr <- array(NA_real_, c(n, m, p_x))
  for (i in seq_len(n)) if (!is.na(sg_all[i])) beta_hat_arr[i, , ] <- G_all[sg_all[i], , ]

  # K-row version for the trajectory metrics
  sizes <- tabulate(sg_all[!is.na(sg_all)], nbins = K_hat)
  ord   <- order(sizes, decreasing = TRUE)
  rows  <- rep(ord, length.out = K)
  Gamma_hat <- G_all[rows, , , drop = FALSE]
  relabel <- match(sg_all, rows)                  # groups beyond K -> NA
  if (anyNA(relabel[!is.na(sg_all)])) {           # send them to the nearest kept group
    for (g in setdiff(unique(sg_all), c(rows, NA))) {
      d <- vapply(rows, function(r) mean((G_all[g, , ] - G_all[r, , ])^2, na.rm = TRUE), 0)
      relabel[which(sg_all == g)] <- which.min(d)
    }
  }
  subject_group <- relabel
  subject_group[is.na(subject_group)] <- 1L
  group_matrix  <- matrix(subject_group, n, m)

  list(subject_group = subject_group,
       gamma_hat     = .collapse_traj_pagfl(Gamma_hat),
       Gamma_hat     = Gamma_hat,
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       K_hat         = K_hat,
       lambda        = fit$IC$lambda,
       alpha         = NULL,
       time_sec      = t1 - t0,
       fit           = fit)
}

# K x m scalar summary (value for p = 1, L2 norm over covariates otherwise),
# the same reduction the other baselines use for gamma_hat.
.collapse_traj_pagfl <- function(G) {
  out <- matrix(NA_real_, dim(G)[1], dim(G)[2])
  for (k in seq_len(dim(G)[1])) for (tt in seq_len(dim(G)[2]))
    out[k, tt] <- if (dim(G)[3] == 1L) G[k, tt, 1L] else sqrt(sum(G[k, tt, ]^2))
  out
}

