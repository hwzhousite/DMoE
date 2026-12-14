##############################################################################
#  utils_realdata.R  (auto-converted from src/realdata/utils_realdata.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Helpers shared by the real-data estimators: RDS saving and the
# individual-spline building blocks. Every estimator follows the contract
# `f(Y_hist, X_hist, t_end, ...) -> list(beta = n x (p+1) matrix or (p+1) vector)`
# used by `backtest()` in `realData/03_backtest_framework.Rmd`.

# Source: `NIPS2026/Empirical/estimators.R` lines 1-42 and 469-578 (verbatim).

##############################################################################
#  estimators.R  —  Beta estimator functions for the backtest framework
#
#  Each function follows the contract:
#    f(Y_hist, X_hist, t_end, ...) -> list($beta)
#
#  Arguments:
#    Y_hist    : n × W matrix — returns in window [t-WIDTH, t-1]
#    X_hist    : n × W × p array — characteristics in same window
#    t_end     : integer — prediction target month (NOT included in Y/X_hist)
#    MV_hist   : n × W matrix — log market-cap (optional, for segmentation)
#    ...       : estimator-specific parameters
#
#  Return value:
#    list($beta) where $beta is either:
#      (p+1) vector  — shared beta, broadcast to all n firms
#      n × (p+1) matrix — firm-specific beta
#
#  Available estimators:
#    est_homogeneous       pooled OLS + causal rolling mean
#    est_seg_spline        segmented OLS (K size deciles) + rolling-mean + spline
#    est_seg_spline_merge  segmented + spline + adaptive fusion
#
#  RDS saving (NEW):
#    Every estimator accepts two optional arguments:
#      save_dir : character — directory to write RDS files (NULL = no save)
#      save_tag : character — strategy label used in filename
#                 (defaults to the estimator's canonical name)
#    Files are written as:  <save_dir>/<save_tag>_t<t_end>.rds
#    The saved object is the full result list returned by the estimator.
##############################################################################

# ==== internal helper: write strategy result to disk ========================

## ── internal helper: write strategy result to disk ─────────────────────────
.save_strategy_rds <- function(result, save_dir, save_tag, t_end) {
  if (is.null(save_dir) || is.na(save_dir) || !nzchar(save_dir)) return(invisible(NULL))
  if (!dir.exists(save_dir))
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  fn <- file.path(save_dir, sprintf("%s_t%s.rds", save_tag, as.character(t_end)))
  saveRDS(result, fn)
  invisible(fn)
}

# ==== shared internal helpers ===============================================

## ── shared internal helpers ─────────────────────────────────────────────────

#' Build cubic B-spline basis on [0,1] with W rows and DF columns.
#' @noRd
.indiv_make_basis <- function(W, df, degree = 3L) {
  s_grid <- seq(0, 1, length.out = W)
  bs(s_grid, df = df, degree = degree, intercept = TRUE)[, , drop = FALSE]
}

#' Per-firm B-spline ridge fit on the Kronecker design.
#'
#' Model:  y_i(s) = x̃_i(s)' Θ_i b(s) + ε,    x̃ = (1, x)
#' Vectorised: y_i = Z_i · vec_row(Θ_i),  with
#'   Z_i[s, (j-1)·DF + d] = x̃_i(s)_j · b_d(s),  s = 1..W, j = 1..(p+1), d = 1..DF
#' Closed form: θ_i = (Z_i' Z_i + λ I)^{-1} Z_i' y_i.
#'
#' Returns θ_i as a length-((p+1)·DF) vector ordered row-major in (j, d):
#'   (j=1, d=1..DF), (j=2, d=1..DF), ..., (j=p+1, d=1..DF).
#'
#' Returns TWO fitted-value paths on the full W-grid (always non-NA when ok=TRUE):
#'   fv     — uses x̃_i(s) row-by-row; NAs in X impute via firm-mean x̄_i so the
#'            path is complete for every fitted firm. This is the "as-observed"
#'            path tied to the firm's covariate trajectory.
#'   fv_rep — representative path under the firm's mean covariate x̄_i:
#'              fv_rep(s) = x̄_i' Θ_i b(s)
#'            This isolates trajectory SHAPE from covariate variation and is
#'            robust to panel-level missingness in X.
#' @noRd
.indiv_fit_firm <- function(y_win, X1_win, B_win, lambda,
                            min_obs) {
  W       <- length(y_win)
  DF      <- ncol(B_win)
  p1      <- ncol(X1_win)            # = p + 1 (intercept already prepended)
  pq      <- p1 * DF

  ok_rows <- !is.na(y_win) & rowSums(is.na(X1_win)) == 0L
  if (sum(ok_rows) < min_obs) {
    return(list(theta  = rep(NA_real_, pq),
                fv     = rep(NA_real_, W),
                fv_rep = rep(NA_real_, W),
                ok     = FALSE))
  }

  y_v <- y_win[ok_rows]
  X_v <- X1_win[ok_rows, , drop = FALSE]
  B_v <- B_win[ok_rows, , drop = FALSE]

  Z <- matrix(0, nrow = sum(ok_rows), ncol = pq)
  for (j in seq_len(p1)) {
    cols <- ((j - 1L) * DF + 1L):(j * DF)
    Z[, cols] <- X_v[, j] * B_v
  }

  ZtZ   <- crossprod(Z) + lambda * diag(pq)
  Zty   <- crossprod(Z, y_v)
  theta <- tryCatch(solve(ZtZ, Zty), error = function(e) NULL)
  if (is.null(theta)) {
    return(list(theta  = rep(NA_real_, pq),
                fv     = rep(NA_real_, W),
                fv_rep = rep(NA_real_, W),
                ok     = FALSE))
  }
  theta <- as.numeric(theta)
  Theta <- matrix(theta, nrow = p1, ncol = DF, byrow = TRUE)  # p1 × DF

  # Firm-mean covariates (over rows with complete X1; intercept stays 1).
  x_bar <- colMeans(X1_win, na.rm = TRUE)
  x_bar[!is.finite(x_bar)] <- 0
  x_bar[1] <- 1   # intercept is always 1

  # fv_rep(s) = x̄_i' Θ_i b(s) for every s — guaranteed complete length-W path.
  # Compute as t(Θ) %*% x̄ (length DF), then B_win %*% (·) (length W).
  coef_path <- drop(crossprod(Theta, x_bar))           # length DF
  fv_rep    <- as.numeric(B_win %*% coef_path)         # length W

  # As-observed fv path: impute missing rows with x̄_i.
  X_imp <- X1_win
  na_mask <- rowSums(is.na(X1_win)) > 0L
  if (any(na_mask)) {
    for (j in seq_len(p1)) {
      X_imp[is.na(X_imp[, j]), j] <- x_bar[j]
    }
  }
  Z_full <- matrix(0, nrow = W, ncol = pq)
  for (j in seq_len(p1)) {
    cols <- ((j - 1L) * DF + 1L):(j * DF)
    Z_full[, cols] <- X_imp[, j] * B_win
  }
  fv <- as.numeric(Z_full %*% theta)

  list(theta = theta, fv = fv, fv_rep = fv_rep, ok = TRUE)
}

#' Reshape θ (length p1·DF) → Θ (p1 × DF) and evaluate at basis vector b.
#' Returns a length-p1 coefficient vector at the requested time point.
#' @noRd
.indiv_eval_theta <- function(theta_vec, b_vec, p1, DF) {
  Theta <- matrix(theta_vec, nrow = p1, ncol = DF, byrow = TRUE)
  as.numeric(Theta %*% b_vec)
}

#' Evaluate group spline at the last K_AVG window points and average,
#' mirroring the K_AVG averaging used by est_seg_spline / _merge.
#' Returns a length-p1 vector — the predicted beta at t_end.
#' @noRd
.indiv_eval_kavg <- function(theta_vec, B_win, K_AVG, p1, DF) {
  W       <- nrow(B_win)
  avg_pts <- seq(max(1L, W - K_AVG + 1L), W)
  Theta   <- matrix(theta_vec, nrow = p1, ncol = DF, byrow = TRUE)
  # B_win[avg_pts, ] is K_AVG × DF; (Theta %*% t(B_win[avg_pts, ])) is p1 × K_AVG
  rowMeans(Theta %*% t(B_win[avg_pts, , drop = FALSE]))
}

## ══════════════════════════════════════════════════════════════════════════════

