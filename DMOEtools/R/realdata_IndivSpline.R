##############################################################################
#  IndivSpline.R  (auto-converted from src/realdata/IndivSpline.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/estimators.R`, lines 579-729 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("IndivSpline")`.

##  est_indiv_spline — Coefficient-space K-means
## ══════════════════════════════════════════════════════════════════════════════
#  Algorithm (one rolling window of W months ending at t_end - 1):
#
#    Step 1 — Build basis B (W × DF) on [0,1].
#    Step 2 — For each firm i with ≥ MIN_OBS valid window obs:
#               Fit θ_i ∈ ℝ^{(p+1)·DF} via Kronecker ridge regression
#               of y on (1, X) ⊗ B with penalty LAMBDA.
#    Step 3 — K-means on Θ_mat = rbind({θ_i : ok}) with K clusters
#               (clustering in coefficient space).
#    Step 4 — Cluster mean Θ_k = colMeans({θ_i : g_i = k}).
#    Step 5 — Predicted beta for t_end:
#               β_k = mean over s ∈ [W-K_AVG+1, W] of (Θ_k matricised) · b(s).
#               β_i = β_{g_i}, broadcast across firms with valid θ_i.
#
#  Returns the standard estimator contract:
#    list(beta = n × (p+1) matrix, seg = n cluster labels, ...)
#
#  Parameters (via ...):
#    K              integer — number of clusters         [default 2L]
#    DF_SPLINE      integer — basis dimension            [default 6L]
#    DEGREE         integer — spline degree              [default 3L]
#    LAMBDA         numeric — ridge penalty              [default 0.1]
#    K_AVG          integer — endpoint averaging window  [default 12L]
#    MIN_OBS_FIRM   integer — min valid window obs       [default auto]
#    KM_NSTART      integer — k-means restarts           [default 20L]
#    KM_ITER        integer — k-means max iterations     [default 100L]
#' est_indiv_spline
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_IndivSpline.R}) for the algorithm description.
#'
#' @param Y_hist See source (default in usage).
#' @param X_hist See source (default in usage).
#' @param t_end See source (default in usage).
#' @param MV_hist See source (default in usage).
#' @param K See source (default in usage).
#' @param DF_SPLINE See source (default in usage).
#' @param DEGREE See source (default in usage).
#' @param LAMBDA See source (default in usage).
#' @param K_AVG See source (default in usage).
#' @param MIN_OBS_FIRM See source (default in usage).
#' @param KM_NSTART See source (default in usage).
#' @param KM_ITER See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_indiv_spline <- function(Y_hist, X_hist, t_end,
                             MV_hist        = NULL,
                             K              = 2L,
                             DF_SPLINE      = 6L,
                             DEGREE         = 3L,
                             LAMBDA         = 0.1,
                             K_AVG          = 12L,
                             MIN_OBS_FIRM   = NULL,
                             KM_NSTART      = 20L,
                             KM_ITER        = 100L,
                             save_dir       = NULL,
                             save_tag       = "indiv_spline",
                             ...) {
  n  <- nrow(Y_hist)
  W  <- ncol(Y_hist)
  p  <- dim(X_hist)[3]
  p1 <- p + 1L
  pq <- p1 * DF_SPLINE

  if (is.null(MIN_OBS_FIRM))
    MIN_OBS_FIRM <- max(p1 * DF_SPLINE + 1L, 2L * (p1 + DF_SPLINE))

  ## ── Step 1: B-spline basis ────────────────────────────────────────────────
  B_win <- .indiv_make_basis(W, df = DF_SPLINE, degree = DEGREE)

  ## ── Step 2: per-firm ridge fit on Kronecker design ────────────────────────
  theta_mat <- matrix(NA_real_, n, pq)
  ok_firm   <- logical(n)

  for (i in seq_len(n)) {
    y_win  <- Y_hist[i, ]
    X_win  <- matrix(X_hist[i, , ], nrow = W, ncol = p)
    X1_win <- cbind(1, X_win)                           # W × (p+1)
    fit <- .indiv_fit_firm(y_win, X1_win, B_win,
                           lambda = LAMBDA, min_obs = MIN_OBS_FIRM)
    if (!fit$ok) next
    theta_mat[i, ] <- fit$theta
    ok_firm[i]     <- TRUE
  }

  n_ok <- sum(ok_firm)
  if (n_ok < max(K * 5L, 50L)) {
    result <- list(beta     = matrix(NA_real_, n, p1),
                   seg      = rep(NA_integer_, n),
                   t_end    = t_end,
                   strategy = save_tag,
                   reason   = sprintf("only %d firms with valid spline fits", n_ok))
    .save_strategy_rds(result, save_dir, save_tag, t_end)
    return(result)
  }

  ## ── Step 3: K-means in coefficient space ──────────────────────────────────
  theta_valid <- theta_mat[ok_firm, , drop = FALSE]
  km <- tryCatch(
    kmeans(theta_valid, centers = K,
           nstart = KM_NSTART, iter.max = KM_ITER),
    error = function(e) NULL
  )
  if (is.null(km)) {
    result <- list(beta     = matrix(NA_real_, n, p1),
                   seg      = rep(NA_integer_, n),
                   t_end    = t_end,
                   strategy = save_tag,
                   reason   = "kmeans failed")
    .save_strategy_rds(result, save_dir, save_tag, t_end)
    return(result)
  }

  ## ── Step 4: cluster-mean Θ_k in coefficient space ─────────────────────────
  Theta_centers <- matrix(NA_real_, K, pq)
  cluster_size  <- integer(K)
  for (k in seq_len(K)) {
    idx_k <- which(km$cluster == k)
    cluster_size[k] <- length(idx_k)
    if (length(idx_k) >= 2L) {
      Theta_centers[k, ] <- colMeans(theta_valid[idx_k, , drop = FALSE])
    } else if (length(idx_k) == 1L) {
      Theta_centers[k, ] <- theta_valid[idx_k, ]
    }
  }

  ## ── Step 5: K_AVG-averaged endpoint evaluation per cluster ────────────────
  beta_centers <- matrix(NA_real_, K, p1)
  for (k in seq_len(K)) {
    if (!any(is.na(Theta_centers[k, ]))) {
      beta_centers[k, ] <- .indiv_eval_kavg(Theta_centers[k, ], B_win,
                                            K_AVG = K_AVG, p1 = p1,
                                            DF    = DF_SPLINE)
    }
  }

  ## ── Broadcast cluster β to each firm ──────────────────────────────────────
  seg_out  <- rep(NA_integer_, n)
  beta_out <- matrix(NA_real_, n, p1)

  ok_idx_global <- which(ok_firm)
  for (ii in seq_along(ok_idx_global)) {
    i_firm <- ok_idx_global[ii]
    k_i    <- km$cluster[ii]
    seg_out[i_firm] <- k_i
    if (!any(is.na(beta_centers[k_i, ])))
      beta_out[i_firm, ] <- beta_centers[k_i, ]
  }

  result <- list(
    beta          = beta_out,
    seg           = seg_out,
    beta_centers  = beta_centers,    # K × (p+1) cluster β at t_end
    Theta_centers = Theta_centers,   # K × ((p+1)·DF) coefficient centers
    cluster_size  = cluster_size,
    n_ok          = n_ok,
    config        = list(K = K, DF_SPLINE = DF_SPLINE, DEGREE = DEGREE,
                         LAMBDA = LAMBDA, K_AVG = K_AVG,
                         MIN_OBS_FIRM = MIN_OBS_FIRM,
                         space = "coefficient"),
    t_end         = t_end,
    strategy      = save_tag
  )

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

## ══════════════════════════════════════════════════════════════════════════════

