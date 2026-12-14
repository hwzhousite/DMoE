##############################################################################
#  RegionalSplineFV.R  (auto-converted from src/RegionalSplineFV.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 811-989 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("RegionalSplineFV")` loads them in the right order.

# ==== METHOD 5: REGIONAL SPLINE + PER-REGION FITTED-VALUE k-MEANS ===========

#' Fit per-subject B-splines on hard non-overlapping sub-regions, cluster on
#' per-region fitted-value submatrices, then aggregate via majority vote,
#' with optional homogeneous Z.
#'
#' Key difference from Method 3: per-region k-means uses the n x |t_r|
#' fitted-value submatrix (|t_r| = time points in region r) rather than the
#' n x pq coefficient matrix. Group trajectories are within-group means of
#' per-region fitted values stitched across regions.
#'
#' @param Y          n x m outcome matrix  (NAs allowed)
#' @param X          n x m x p heterogeneous covariate array  (NAs allowed)
#' @param Z          n x m x r homogeneous covariate array (NULL = omit)
#' @param K          number of groups
#' @param df         B-spline df per region
#' @param n_region   number of hard sub-regions  (NULL = auto ~5)
#' @param lambda     ridge penalty for het spline  (default 1e-3)
#' @param lambda_z   ridge penalty for alpha  (default 1e-4)
#' @param km_nstart  k-means restarts per region  (default 20)
#' @param min_obs    min valid obs in a region to fit spline  (NULL = df+1)
#'
#' @return list(subject_group, gamma_hat [K x m], group_matrix [n x m],
#'              alpha [r] | NULL, fitted_values [n x m],
#'              region_labels, region_breaks, time_sec, n_region)
#' @export
fit_regional_spline_fv <- function(Y, X, Z = NULL,
                                   K         = 2L,
                                   df        = 6L,
                                   n_region  = NULL,
                                   lambda    = 1e-3,
                                   lambda_z  = 1e-4,
                                   km_nstart = 20L,
                                   min_obs   = NULL) {

  n <- nrow(Y); m <- ncol(Y)
  t_global <- seq(0, 1, length.out = m)
  if (is.null(min_obs))  min_obs  <- df + 1L
  if (is.null(n_region)) n_region <- max(3L, min(5L, floor(m / (df + 2L))))

  prep  <- .prep_combined(Y, X, Z)
  XZ    <- prep$XZ        # combined (p + r)-dim covariate
  p_x   <- prep$p_x       # original X columns (1..p_x)
  p     <- dim(XZ)[3]     # total covariate dim = p_x + r
  alpha <- NULL            # Z treated heterogeneously; no shared alpha
  q  <- df;  pq <- p * q  # must come AFTER p is set

  region_breaks <- seq(0, 1, length.out = n_region + 1L)
  region_of_t   <- pmax(1L, pmin(
    findInterval(t_global, region_breaks, rightmost.closed = TRUE), n_region))

  t0_clock <- proc.time()["elapsed"]

  # Precompute per-region B-spline knots
  reg_bk <- vector("list", n_region)
  for (r in seq_len(n_region)) {
    t_in_r <- t_global[region_of_t == r]
    lo_r   <- region_breaks[r]; hi_r <- region_breaks[r + 1L]
    u_ref  <- pmax(pmin((t_in_r - lo_r) / (hi_r - lo_r), 1), 0)
    if (length(unique(u_ref)) < df + 1L)
      u_ref <- seq(0, 1, length.out = df + 2L)
    reg_bk[[r]] <- .bs_knots(u_ref, df)
  }

  # Per-subject, per-region coefficient estimation on residualized R
  coef_array <- array(0, dim = c(n, n_region, pq))

  for (r in seq_len(n_region)) {
    lo_r    <- region_breaks[r]; hi_r <- region_breaks[r + 1L]
    t_idx_r <- which(region_of_t == r)
    for (i in seq_len(n)) {
      obs_r <- t_idx_r[!is.na(Y[i, t_idx_r]) & rowSums(is.na(matrix(XZ[i, t_idx_r, ], nrow=length(t_idx_r), ncol=p))) == 0L]
      if (length(obs_r) < min_obs) next
      u_obs    <- pmax(pmin((t_global[obs_r] - lo_r) / (hi_r - lo_r), 1), 0)
      B_r      <- .bs_eval(u_obs, reg_bk[[r]])
      phi_rows <- lapply(seq_along(obs_r),
                         function(j) .phi(XZ[i, obs_r[j], ], B_r[j, ]))
      ys_r     <- Y[i, obs_r]
      Des_r    <- do.call(rbind, phi_rows)
      pen      <- lambda * diag(pq)
      coef_array[i, r, ] <- tryCatch(
        as.numeric(solve(crossprod(Des_r) + pen, t(Des_r) %*% ys_r)),
        error = function(e) rep(0, pq)
      )
    }
  }

  # Evaluate per-subject fitted values on the full m-point grid
  fitted_values <- matrix(NA_real_, nrow = n, ncol = m)
  beta_vec_arr  <- array(NA_real_, dim = c(n, m, p_x))  # per-subject per-cov
  for (r in seq_len(n_region)) {
    lo_r    <- region_breaks[r]; hi_r <- region_breaks[r + 1L]
    t_idx_r <- which(region_of_t == r)
    for (i in seq_len(n)) {
      coef_r <- coef_array[i, r, ]
      if (!all(is.finite(coef_r))) next
      Theta_i <- matrix(coef_r, nrow = p, ncol = q, byrow = FALSE)
      for (t in t_idx_r) {
        u_t  <- pmax(pmin((t_global[t] - lo_r) / (hi_r - lo_r), 1), 0)
        b_t  <- as.numeric(.bs_eval(u_t, reg_bk[[r]]))
        gvec <- as.numeric(Theta_i %*% b_t)
        gvec_x <- gvec[seq_len(p_x)]    # X-block only -> correct scale
        fitted_values[i, t] <- if (p_x == 1L) gvec_x[1L] else sqrt(sum(gvec_x^2))
        beta_vec_arr[i, t, ] <- gvec_x   # store full p_x-vector
      }
    }
  }

  # Per-region k-means on the n x |t_r| fitted-value submatrix
  region_labels <- matrix(NA_integer_, nrow = n, ncol = n_region)
  for (r in seq_len(n_region)) {
    t_idx_r <- which(region_of_t == r)
    fv_r    <- fitted_values[, t_idx_r, drop = FALSE]   # n x |t_r|
    valid   <- which(rowSums(!is.finite(fv_r)) == 0L)
    if (length(valid) < K) { region_labels[, r] <- 1L; next }
    km_r <- tryCatch(
      kmeans(fv_r[valid, , drop = FALSE], centers = K,
             nstart = km_nstart, iter.max = 200L),
      error = function(e) {
        warning(sprintf("fit_regional_spline_fv: kmeans region %d \u2014 %s",
                        r, conditionMessage(e)))
        list(cluster = rep(1L, length(valid)))
      }
    )
    region_labels[valid, r] <- as.integer(km_r$cluster)
    region_labels[is.na(region_labels[, r]), r] <- 1L
  }

  # Align region labels then majority vote
  aligned_labels       <- region_labels
  aligned_labels[, 1L] <- region_labels[, 1L]
  if (n_region > 1L)
    for (r in 2L:n_region)
      aligned_labels[, r] <- .align_to_ref(region_labels[, r],
                                           region_labels[, 1L], K)

  subject_group <- .majority_vote(aligned_labels, K)

  # Group trajectories: within-group means of per-region fitted values
  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))  # K x m x p_x
  for (r in seq_len(n_region)) {
    t_idx_r <- which(region_of_t == r)
    for (k in seq_len(K)) {
      idx_k <- which(subject_group == k)
      if (length(idx_k) == 0L) next
      gm <- colMeans(fitted_values[idx_k, t_idx_r, drop = FALSE], na.rm = TRUE)
      if (any(!is.finite(gm))) next
      gamma_hat[k, t_idx_r] <- gm
      for (j in seq_len(p_x))
        Gamma_hat[k, t_idx_r, j] <- colMeans(
          matrix(beta_vec_arr[idx_k, t_idx_r, j],
                 nrow = length(idx_k)), na.rm = TRUE)
    }
  }

  # group_matrix: region-specific labels broadcast to time points
  group_matrix <- matrix(NA_integer_, nrow = n, ncol = m)
  for (r in seq_len(n_region))
    group_matrix[, which(region_of_t == r)] <- aligned_labels[, r]

  # Broadcast K x m x p -> n x m x p
  beta_hat_arr <- Gamma_hat[subject_group, , , drop = FALSE]
  list(subject_group  = subject_group,
       gamma_hat      = gamma_hat,
       Gamma_hat      = Gamma_hat,         # K x m x p_x estimated group trajectories
       beta_hat_arr   = beta_hat_arr,
       group_matrix   = group_matrix,
       alpha          = alpha,
       fitted_values  = fitted_values,
       region_labels  = aligned_labels,
       region_breaks  = region_breaks,
       time_sec       = proc.time()["elapsed"] - t0_clock,
       n_region       = n_region)
}

