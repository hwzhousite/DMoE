##############################################################################
#  KernelPilot.R  (auto-converted from src/KernelPilot.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 1336-1494 (verbatim). Depends on `utils_baseline.Rmd` and `HetRegL1.Rmd`;
# `load_methods("KernelPilot")` loads them in the right order.

# ==== METHOD 8: KERNEL RIDGE PILOT + K-MEANS (Steps 1-2 of HetRegL1 without ADMM fusion) ===

#
#' Per-subject local kernel ridge pilot estimates, clustered via k-means.
#'
#' This is a standalone baseline consisting of exactly the first two steps
#' of fit_het_reg_l1 (Ma & Huang 2015 adaptation), without the ADMM fusion
#' step. It isolates what a pointwise nonparametric estimator can achieve:
#'
#'   Step 1. Residualise Y on Z (pooled per-time ridge, same as HetRegL1).
#'
#'   Step 2. Per-subject local kernel ridge pilot:
#'             A_it = sum_s K_h(s,t) x_is x_is' + lambda_r * I
#'             c_it = sum_s K_h(s,t) x_is R_is
#'             v_hat[i,t,] = solve(A_it, c_it)
#'
#'   Step 3. At each time t, run k-means on v_hat[valid,t,] with K clusters.
#'           Rolling Hungarian alignment + majority vote -> subject_group.
#'
#' Use as a reference to measure the contribution of fusion (ADMM) above
#' the raw kernel pilot. HetRegL1 should always beat this on merging settings;
#' if it does not, the ADMM fusion is adding noise rather than signal.
#'
#' @param Y         n x m  (NAs allowed)
#' @param X         n x m x p_x
#' @param Z         n x m x r  or NULL
#' @param K         number of groups
#' @param h         kernel bandwidth (default 0.25)
#' @param lambda_r  ridge penalty for pilot regression (default 1e-3)
#' @param lambda_z  ridge penalty for Z residualisation (default 1e-4)
#' @param km_nstart k-means random restarts (default 20)
#' @param min_obs_t minimum valid subjects at t to run k-means (default K+1)
#' @export
fit_kernel_pilot <- function(Y, X, Z = NULL, K = 2L,
                             h         = 0.25,
                             lambda_r  = 1e-3,
                             lambda_z  = 1e-4,
                             km_nstart = 20L,
                             min_obs_t = NULL) {

  n <- nrow(Y); m <- ncol(Y)
  t_global <- seq(0, 1, length.out = m)
  p_x <- dim(X)[3]
  if (is.null(min_obs_t)) min_obs_t <- K + 1L

  t0_clock <- proc.time()["elapsed"]

  # ── Step 1: residualise Y on Z ────────────────────────────────────────
  R     <- Y
  alpha <- NULL
  if (!is.null(Z)) {
    r_z   <- dim(Z)[3]
    alpha <- matrix(NA_real_, m, r_z)
    for (t in seq_len(m)) {
      obs_t <- which(!is.na(Y[, t]) &
                       rowSums(is.na(matrix(Z[, t, ], nrow=n, ncol=r_z))) == 0L)
      if (length(obs_t) < r_z + 1L) next
      Z_t   <- matrix(Z[obs_t, t, ], nrow=length(obs_t), ncol=r_z)
      y_t   <- Y[obs_t, t]
      a_t   <- tryCatch(
        as.numeric(solve(crossprod(Z_t) + lambda_z * diag(r_z), t(Z_t) %*% y_t)),
        error = function(e) rep(0, r_z))
      alpha[t, ]  <- a_t
      R[obs_t, t] <- y_t - as.numeric(Z_t %*% a_t)
    }
  }

  # ── Step 2: per-subject local kernel ridge pilot estimates ────────────
  # v_hat[i, t, ] = A_it^{-1} c_it  (Shujie Ma nonparametric estimator)
  pen_r <- lambda_r * diag(p_x)
  v_hat <- array(NA_real_, dim = c(n, m, p_x))

  for (i in seq_len(n)) {
    obs_i <- which(!is.na(R[i, ]) &
                     rowSums(is.na(matrix(X[i, , ], nrow=m, ncol=p_x))) == 0L)
    if (length(obs_i) < 2L) next
    x_obs <- matrix(X[i, obs_i, ], nrow=length(obs_i), ncol=p_x)
    r_obs <- R[i, obs_i]
    t_obs <- t_global[obs_i]
    for (t in seq_len(m)) {
      w    <- exp(-(t_obs - t_global[t])^2 / (2 * h^2))
      if (sum(w) < 1e-10) next
      Xw   <- x_obs * w
      A_it <- crossprod(Xw, x_obs) + pen_r
      c_it <- as.numeric(t(Xw) %*% r_obs)
      v_hat[i, t, ] <- tryCatch(
        as.numeric(solve(A_it, c_it)),
        error = function(e) rep(NA_real_, p_x))
    }
  }

  # ── Step 3: per-time k-means on pilot estimates ───────────────────────
  time_labels <- matrix(NA_integer_, nrow = n, ncol = m)

  for (t in seq_len(m)) {
    v_t   <- matrix(v_hat[, t, ], nrow = n, ncol = p_x)
    valid <- which(rowSums(is.na(v_t)) == 0L)
    if (length(valid) < min_obs_t) next

    km_t <- tryCatch(
      kmeans(v_t[valid, , drop=FALSE],
             centers = K, nstart = km_nstart, iter.max = 200L),
      error = function(e) list(cluster = rep(1L, length(valid))))

    lbl_t        <- rep(NA_integer_, n)
    lbl_t[valid] <- as.integer(km_t$cluster)

    if (t == 1L || all(is.na(time_labels[, t - 1L]))) {
      time_labels[, t] <- lbl_t
    } else {
      time_labels[, t] <- .align_to_ref(lbl_t, time_labels[, t - 1L], K)
    }
  }

  # Fill gaps; majority vote -> subject_group
  for (i in seq_len(n)) {
    na_t    <- which(is.na(time_labels[i, ]))
    valid_t <- which(!is.na(time_labels[i, ]))
    if (length(valid_t) == 0L) { time_labels[i, ] <- 1L; next }
    for (t in na_t)
      time_labels[i, t] <- time_labels[i, valid_t[which.min(abs(valid_t - t))]]
  }

  subject_group <- .majority_vote(time_labels, K)
  group_matrix  <- time_labels
  for (i in seq_len(n))
    group_matrix[i, is.na(group_matrix[i, ])] <- subject_group[i]

  # ── Group trajectories ────────────────────────────────────────────────
  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))

  for (k in seq_len(K)) {
    idx_k <- which(subject_group == k)
    if (length(idx_k) == 0L) next
    for (t in seq_len(m)) {
      v_kt <- matrix(v_hat[idx_k, t, ], nrow = length(idx_k), ncol = p_x)
      ok   <- which(rowSums(is.na(v_kt)) == 0L)
      if (length(ok) == 0L) next
      mean_v            <- colMeans(v_kt[ok, , drop = FALSE])
      gamma_hat[k, t]   <- if (p_x == 1L) mean_v[1L] else sqrt(sum(mean_v^2))
      Gamma_hat[k, t, ] <- mean_v
    }
  }

  beta_hat_arr <- Gamma_hat[subject_group, , , drop = FALSE]

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       alpha         = alpha,
       v_hat         = v_hat,       # pilot estimates (n x m x p_x)
       time_sec      = proc.time()["elapsed"] - t0_clock)
}

