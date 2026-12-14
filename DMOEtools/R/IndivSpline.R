##############################################################################
#  IndivSpline.R  (auto-converted from src/IndivSpline.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 396-519 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("IndivSpline")` loads them in the right order.

# ==== METHOD 2: INDIVIDUALIZED SPLINE + COEFFICIENT k-MEANS (bandwidth windows, global clustering) ===

#' Fit individualized B-splines with bandwidth window control, cluster on
#' concatenated window coefficient vectors, with optional homogeneous Z.
#'
#' For each subject i and window center t_c, a ridge-penalized WLS spline
#' is fitted using only observations inside [t_c - delta, t_c + delta].
#' Coefficient vectors are concatenated across windows into a subject feature
#' vector (length n_win * pq) and clustered via k-means.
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
#'              alpha [r] | NULL, time_sec, t_centers, delta, n_win)
#' @export
fit_indiv_spline <- function(Y, X, Z = NULL, K = 2L, df = 6L,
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

  # ── Global reference knots from all observed time points ─────────────
  # Use the full t_global grid so the knot structure is shared across
  # subjects; the ridge penalty regularises sparsely-observed subjects.
  global_bk <- .bs_knots(t_global, df)

  # ── Per-subject global ridge spline ───────────────────────────────────
  # For each subject fit one ridge regression on their observed (t, XZ, Y)
  # triples using the global B-spline basis. Missing (i,t) are skipped.
  coef_mat <- matrix(NA_real_, nrow = n, ncol = pq)

  for (i in seq_len(n)) {
    obs_i <- which(!is.na(Y[i, ]) &
                     rowSums(is.na(matrix(XZ[i, , ], nrow = m, ncol = p))) == 0L)
    if (length(obs_i) < df + 1L) next       # too few observations

    B_i      <- .bs_eval(t_global[obs_i], global_bk)   # |obs_i| x q
    phi_rows <- lapply(obs_i,
                       function(t) .phi(XZ[i, t, ], B_i[match(t, obs_i), ]))
    Des_i    <- do.call(rbind, phi_rows)
    ys_i     <- Y[i, obs_i]
    pen      <- lambda * diag(pq)
    coef_mat[i, ] <- tryCatch(
      as.numeric(solve(crossprod(Des_i) + pen, t(Des_i) %*% ys_i)),
      error = function(e) rep(NA_real_, pq)
    )
  }

  valid <- which(apply(coef_mat, 1, function(r) all(is.finite(r))))
  if (length(valid) < K) {
    warning("fit_indiv_spline: too few valid subjects for k-means.")
    return(list(subject_group = rep(1L, n),
                gamma_hat     = matrix(NA_real_, K, m),
                Gamma_hat     = array(NA_real_, dim = c(K, m, p_x)),
                beta_hat_arr  = array(NA_real_, dim = c(n, m, p_x)),
                group_matrix  = matrix(1L, n, m),
                alpha         = alpha,
                time_sec      = proc.time()["elapsed"] - t0_clock))
  }

  # ── k-means on coefficient vectors ────────────────────────────────────
  km <- tryCatch(
    kmeans(coef_mat[valid, , drop = FALSE],
           centers = K, nstart = km_nstart, iter.max = 100L),
    error = function(e) list(cluster = rep(1L, length(valid)))
  )
  subject_group           <- rep(NA_integer_, n)
  subject_group[valid]    <- as.integer(km$cluster)
  subject_group[is.na(subject_group)] <- 1L
  group_matrix <- matrix(subject_group, nrow = n, ncol = m)

  # ── Group trajectories: mean Theta_k evaluated on global grid ─────────
  B_global <- .bs_eval(t_global, global_bk)   # m x q

  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))

  for (k in seq_len(K)) {
    idx_k <- which(subject_group == k)
    if (length(idx_k) == 0L) next
    mean_coef <- colMeans(coef_mat[idx_k, , drop = FALSE], na.rm = TRUE)
    if (any(!is.finite(mean_coef))) next
    Theta_k  <- matrix(mean_coef, nrow = p, ncol = q, byrow = FALSE)
    Theta_kx <- Theta_k[seq_len(p_x), , drop = FALSE]
    for (t in seq_len(m)) {
      gvec <- as.numeric(Theta_kx %*% B_global[t, ])
      gamma_hat[k, t]   <- if (p_x == 1L) gvec[1L] else sqrt(sum(gvec^2))
      Gamma_hat[k, t, ] <- gvec
    }
  }

  # Broadcast K x m x p_x -> n x m x p_x
  beta_hat_arr <- Gamma_hat[subject_group, , , drop = FALSE]

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       alpha         = alpha,
       time_sec      = proc.time()["elapsed"] - t0_clock)
}

