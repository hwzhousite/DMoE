##############################################################################
#  IndivSplineFV.R  (auto-converted from src/realdata/IndivSplineFV.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/estimators.R`, lines 730-890 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("IndivSplineFV")`.

##  est_indiv_spline_fv — Fitted-value-space K-means
## ══════════════════════════════════════════════════════════════════════════════
#  Identical to est_indiv_spline except Step 3 clusters on FITTED-VALUE PATHS
#  rather than on coefficient vectors. Two FV path definitions are supported
#  via FV_TYPE:
#
#    FV_TYPE = "representative" (default, recommended for unbalanced panels):
#       f_i^rep(s) = x̄_i' Θ_i b(s),   s = 1..W
#       where x̄_i is the firm's mean covariate vector over the window.
#       Path is complete for every fitted firm regardless of NA pattern in X.
#       Captures trajectory SHAPE under the firm's typical covariate level.
#
#    FV_TYPE = "as_observed":
#       f_i^obs(s) = x̃_i(s)' Θ_i b(s)
#       NAs in x̃_i(s) imputed by x̄_i so the path is complete.
#       Reflects each firm's actual covariate trajectory, not just its mean.
#
#  Step 4 uses cluster-mean Θ_k (average θ_i in coefficient space) to evaluate
#  β_k at t_end via the basis — coefficient averaging is the coherent way to
#  produce a (p+1)-vector prediction.
#
#  Why this differs from est_indiv_spline:
#    Two firms with very different θ_i may produce nearly identical f_i —
#    coefficient k-means separates them, fitted-value k-means does not.
#    In high-p panels, the W-d fitted-value space is lower-dimensional and
#    scale-consistent, often giving cleaner cluster separation.
#
#  Parameters (via ...):  same as est_indiv_spline plus
#    FV_TYPE        "representative" or "as_observed"  [default "representative"]
#' est_indiv_spline_fv
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_IndivSplineFV.R}) for the algorithm description.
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
#' @param FV_TYPE See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_indiv_spline_fv <- function(Y_hist, X_hist, t_end,
                                MV_hist        = NULL,
                                K              = 2L,
                                DF_SPLINE      = 6L,
                                DEGREE         = 3L,
                                LAMBDA         = 0.1,
                                K_AVG          = 12L,
                                MIN_OBS_FIRM   = NULL,
                                KM_NSTART      = 20L,
                                KM_ITER        = 100L,
                                FV_TYPE        = c("representative", "as_observed"),
                                save_dir       = NULL,
                                save_tag       = "indiv_spline_fv",
                                ...) {
  FV_TYPE <- match.arg(FV_TYPE)

  n  <- nrow(Y_hist)
  W  <- ncol(Y_hist)
  p  <- dim(X_hist)[3]
  p1 <- p + 1L
  pq <- p1 * DF_SPLINE

  if (is.null(MIN_OBS_FIRM))
    MIN_OBS_FIRM <- max(p1 * DF_SPLINE + 1L, 2L * (p1 + DF_SPLINE))

  ## ── Step 1: B-spline basis ────────────────────────────────────────────────
  B_win <- .indiv_make_basis(W, df = DF_SPLINE, degree = DEGREE)

  ## ── Step 2: per-firm ridge fit + fitted-value path ────────────────────────
  theta_mat <- matrix(NA_real_, n, pq)
  fv_mat    <- matrix(NA_real_, n, W)
  ok_firm   <- logical(n)

  for (i in seq_len(n)) {
    y_win  <- Y_hist[i, ]
    X_win  <- matrix(X_hist[i, , ], nrow = W, ncol = p)
    X1_win <- cbind(1, X_win)
    fit <- .indiv_fit_firm(y_win, X1_win, B_win,
                           lambda = LAMBDA, min_obs = MIN_OBS_FIRM)
    if (!fit$ok) next
    theta_mat[i, ] <- fit$theta
    fv_mat[i, ]    <- if (FV_TYPE == "representative") fit$fv_rep else fit$fv
    ok_firm[i]     <- TRUE
  }

  # Path completeness: with either FV_TYPE the path should be length-W complete
  # for every fitted firm, but guard against numeric edge cases.
  ok_cluster <- ok_firm & rowSums(is.na(fv_mat)) == 0L
  n_ok <- sum(ok_cluster)
  if (n_ok < max(K * 5L, 50L)) {
    result <- list(beta     = matrix(NA_real_, n, p1),
                   seg      = rep(NA_integer_, n),
                   t_end    = t_end,
                   strategy = save_tag,
                   reason   = sprintf("only %d firms with complete fv paths", n_ok))
    .save_strategy_rds(result, save_dir, save_tag, t_end)
    return(result)
  }

  ## ── Step 3: K-means in fitted-value space ─────────────────────────────────
  fv_valid <- fv_mat[ok_cluster, , drop = FALSE]
  km <- tryCatch(
    kmeans(fv_valid, centers = K,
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

  ## ── Step 4: cluster-mean Θ in coefficient space ───────────────────────────
  theta_valid   <- theta_mat[ok_cluster, , drop = FALSE]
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

  ok_idx_global <- which(ok_cluster)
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
    beta_centers  = beta_centers,
    Theta_centers = Theta_centers,
    cluster_size  = cluster_size,
    n_ok          = n_ok,
    config        = list(K = K, DF_SPLINE = DF_SPLINE, DEGREE = DEGREE,
                         LAMBDA = LAMBDA, K_AVG = K_AVG,
                         MIN_OBS_FIRM = MIN_OBS_FIRM,
                         space = "fitted_value",
                         FV_TYPE = FV_TYPE),
    t_end         = t_end,
    strategy      = save_tag
  )

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

