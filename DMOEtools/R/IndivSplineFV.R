##############################################################################
#  IndivSplineFV.R  (auto-converted from src/IndivSplineFV.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 677-810 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("IndivSplineFV")` loads them in the right order.

# ==== METHOD 4: INDIVIDUALIZED SPLINE + FITTED-VALUE k-MEANS (bandwidth windows, global clustering) ===

#' Fit per-subject B-splines in bandwidth windows, evaluate fitted values on
#' the global m-point grid, then run a single k-means on the n x m
#' fitted-value matrix, with optional homogeneous Z.
#'
#' Key difference from Method 2: the clustering feature space is the
#' fitted-value curve (length m) rather than concatenated coefficient
#' vectors (length pq). Global B-spline across all observed time points.
#' geometry-consistent — two subjects with similar trajectories but
#' different coefficient representations will be clustered together.
#'
#' @param Y          n x m outcome matrix  (NAs allowed)
#' @param X          n x m x p heterogeneous covariate array  (NAs allowed)
#' @param Z          n x m x r homogeneous covariate array (NULL = omit)
#' @param K          number of groups
#' @param df         B-spline df per window
#' Note (stale doc in original): delta = half-bandwidth in [0,1] units  (default 0.20)
#' @param lambda     ridge penalty for het spline  (default 1e-3)
#' @param lambda_z   ridge penalty for alpha  (default 1e-4)
#' @param km_nstart  k-means restarts  (default 20)
#'
#' @return list(subject_group, gamma_hat [K x m], group_matrix [n x m],
#'              alpha [r] | NULL, fitted_values [n x m],
#'              time_sec)
#' @export
fit_indiv_spline_fv <- function(Y, X, Z = NULL, K = 2L, df = 6L,
                                lambda    = 1e-3,
                                lambda_z  = 1e-4,
                                km_nstart = 20L) {

  n        <- nrow(Y); m <- ncol(Y)
  t_global <- seq(0, 1, length.out = m)

  prep  <- .prep_combined(Y, X, Z)
  XZ    <- prep$XZ
  p_x   <- prep$p_x
  p     <- dim(XZ)[3]
  alpha <- NULL
  q     <- df; pq <- p * q

  t0_clock <- proc.time()["elapsed"]

  # ── Global reference knots ────────────────────────────────────────────
  global_bk <- .bs_knots(t_global, df)
  B_global  <- .bs_eval(t_global, global_bk)   # m x q

  # ── Per-subject global ridge spline -> fitted values ──────────────────
  fitted_values <- matrix(NA_real_, nrow = n, ncol = m)
  beta_vec_arr  <- array(NA_real_,  dim  = c(n, m, p_x))

  for (i in seq_len(n)) {
    obs_i <- which(!is.na(Y[i, ]) &
                     rowSums(is.na(matrix(XZ[i, , ], nrow = m, ncol = p))) == 0L)
    if (length(obs_i) < df + 1L) next

    B_i      <- B_global[obs_i, , drop = FALSE]
    phi_rows <- lapply(seq_along(obs_i),
                       function(j) .phi(XZ[i, obs_i[j], ], B_i[j, ]))
    Des_i    <- do.call(rbind, phi_rows)
    ys_i     <- Y[i, obs_i]
    pen      <- lambda * diag(pq)
    coef_i   <- tryCatch(
      as.numeric(solve(crossprod(Des_i) + pen, t(Des_i) %*% ys_i)),
      error = function(e) rep(NA_real_, pq)
    )
    if (!all(is.finite(coef_i))) next

    Theta_i  <- matrix(coef_i, nrow = p, ncol = q, byrow = FALSE)
    # Predict on the full m-point grid (including unobserved times)
    for (t in seq_len(m)) {
      gvec   <- as.numeric(Theta_i %*% B_global[t, ])
      gvec_x <- gvec[seq_len(p_x)]
      fitted_values[i, t]   <- if (p_x == 1L) gvec_x[1L] else sqrt(sum(gvec_x^2))
      beta_vec_arr[i, t, ]  <- gvec_x
    }
  }

  # ── k-means on fitted-value curves ────────────────────────────────────
  valid <- which(rowSums(!is.finite(fitted_values)) == 0L)
  na_return <- list(subject_group = rep(1L, n),
                    gamma_hat     = matrix(NA_real_, K, m),
                    Gamma_hat     = array(NA_real_, dim = c(K, m, p_x)),
                    beta_hat_arr  = array(NA_real_, dim = c(n, m, p_x)),
                    group_matrix  = matrix(1L, n, m),
                    alpha         = alpha,
                    fitted_values = fitted_values,
                    time_sec      = proc.time()["elapsed"] - t0_clock)

  if (length(valid) < K) {
    warning("fit_indiv_spline_fv: too few valid subjects for k-means.")
    return(na_return)
  }

  km <- tryCatch(
    kmeans(fitted_values[valid, , drop = FALSE],
           centers = K, nstart = km_nstart, iter.max = 200L),
    error = function(e) {
      warning(sprintf("fit_indiv_spline_fv: kmeans \u2014 %s", conditionMessage(e)))
      list(cluster = rep(1L, length(valid)))
    }
  )
  subject_group        <- rep(1L, n)
  subject_group[valid] <- as.integer(km$cluster)
  group_matrix         <- matrix(subject_group, nrow = n, ncol = m)

  # ── Group trajectories: within-group mean of per-subject beta_vec ─────
  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))

  for (k in seq_len(K)) {
    idx_k <- which(subject_group == k)
    if (length(idx_k) == 0L) next
    gamma_hat[k, ] <- colMeans(fitted_values[idx_k, , drop = FALSE], na.rm = TRUE)
    for (j in seq_len(p_x))
      Gamma_hat[k, , j] <- colMeans(
        beta_vec_arr[idx_k, , j, drop = FALSE], na.rm = TRUE)
  }

  # Broadcast K x m x p_x -> n x m x p_x
  beta_hat_arr <- Gamma_hat[subject_group, , , drop = FALSE]

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       alpha         = alpha,
       fitted_values = fitted_values,
       time_sec      = proc.time()["elapsed"] - t0_clock)
}

