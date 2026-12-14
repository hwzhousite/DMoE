##############################################################################
#  SegSpline.R  (auto-converted from src/realdata/SegSpline.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/estimators.R`, lines 79-203 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("SegSpline")`.

# ==== est_seg_spline ========================================================

## ── est_seg_spline ───────────────────────────────────────────────────────────
#  Segmented OLS (K NYSE size deciles) at each window month w,
#  then causal rolling-mean history, then smoothing spline evaluated at
#  the last K_AVG window points (averaged).
#  Returns an n × (p+1) matrix — each firm gets its size-segment's beta.
#
#  Parameters (passed via ...):
#    MV_hist      n × W log-MV matrix           [required for segmentation]
#    SIZE_BREAKS  numeric vector of quantile cuts [default: deciles 0.1..0.9]
#    SPLINE_DF    integer or NULL (GCV)           [default: NULL]
#    SPLINE_MIN_OBS integer                       [default: 24L]
#    K_AVG        integer                         [default: 12L]
#    exchcd_hist  n × W exchange-code matrix      [optional, for NYSE filter]
#' est_seg_spline
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_SegSpline.R}) for the algorithm description.
#'
#' @param Y_hist See source (default in usage).
#' @param X_hist See source (default in usage).
#' @param t_end See source (default in usage).
#' @param MV_hist See source (default in usage).
#' @param SIZE_BREAKS See source (default in usage).
#' @param SPLINE_DF See source (default in usage).
#' @param SPLINE_MIN_OBS See source (default in usage).
#' @param K_AVG See source (default in usage).
#' @param exchcd_hist See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_seg_spline <- function(Y_hist, X_hist, t_end,
                           MV_hist        = NULL,
                           SIZE_BREAKS    = seq(0.10, 0.90, by = 0.10),
                           SPLINE_DF      = NULL,
                           SPLINE_MIN_OBS = 24L,
                           K_AVG          = 12L,
                           exchcd_hist    = NULL,
                           save_dir       = NULL,
                           save_tag       = "seg_spline",
                           ...) {
  n_firms <- nrow(Y_hist)
  W       <- ncol(Y_hist)
  p       <- dim(X_hist)[3]
  N_SEG   <- length(SIZE_BREAKS) + 1L

  ## Step 1 — per-segment OLS at each window month ───────────────────────────
  beta_lm_seg <- array(NA_real_, dim = c(N_SEG, W, p + 1L))
  seg_hist    <- matrix(NA_integer_, n_firms, W)

  for (w in seq_len(W)) {
    y_w  <- Y_hist[, w];  X_w <- X_hist[, w, ]
    mv_w <- if (!is.null(MV_hist)) MV_hist[, w] else NULL
    ok   <- !is.na(y_w) & rowSums(is.na(X_w)) == 0
    if (!is.null(mv_w)) ok <- ok & !is.na(mv_w)
    if (sum(ok) < N_SEG * (p + 2L)) next

    firm_idx <- which(ok)
    mv_ok    <- if (!is.null(mv_w)) mv_w[firm_idx] else NULL

    ## NYSE or all-stock breakpoints
    if (!is.null(mv_ok)) {
      if (!is.null(exchcd_hist)) {
        ex_w   <- exchcd_hist[firm_idx, w]
        ref_mv <- mv_ok[!is.na(ex_w) & ex_w == 1L]
        if (length(ref_mv) < 10L) ref_mv <- mv_ok
      } else {
        ref_mv <- mv_ok
      }
      brk_w <- quantile(ref_mv, probs = SIZE_BREAKS, na.rm = TRUE)
      seg_w <- as.integer(cut(mv_ok, breaks = c(-Inf, brk_w, Inf),
                               labels = FALSE, right = TRUE))
    } else {
      seg_w <- rep(1L, length(firm_idx))
    }
    seg_hist[firm_idx, w] <- seg_w

    for (s in seq_len(N_SEG)) {
      idx_s <- firm_idx[seg_w == s]
      if (length(idx_s) < p + 2L) next
      fit_s <- tryCatch(
        lm.fit(cbind(1, X_w[idx_s, ]), y_w[idx_s]),
        error = function(e) NULL
      )
      if (!is.null(fit_s) && all(is.finite(coef(fit_s))))
        beta_lm_seg[s, w, ] <- coef(fit_s)
    }
  }

  ## Step 2 — rolling-mean history + spline at last K_AVG points ────────────
  beta_sp_seg <- matrix(NA_real_, N_SEG, p + 1L)

  for (s in seq_len(N_SEG)) {
    for (j in seq_len(p + 1L)) {
      raw_s <- beta_lm_seg[s, , j]   # W-vector of monthly OLS betas

      ## Causal rolling-mean history: rw_hist[w] = mean(raw_s[1..w])
      rw_hist <- rep(NA_real_, W)
      for (w in seq_len(W)) {
        v <- raw_s[seq_len(w)]
        v <- v[!is.na(v) & is.finite(v)]
        if (length(v) > 0L) rw_hist[w] <- mean(v)
      }

      ok_h <- which(!is.na(rw_hist) & is.finite(rw_hist))
      if (length(ok_h) < SPLINE_MIN_OBS) next

      sp_fit <- tryCatch({
        if (is.null(SPLINE_DF))
          smooth.spline(x = ok_h, y = rw_hist[ok_h], cv = FALSE)
        else
          smooth.spline(x = ok_h, y = rw_hist[ok_h],
                        df = min(SPLINE_DF, length(ok_h) - 1L))
      }, error = function(e) NULL)
      if (is.null(sp_fit)) next

      avg_pts <- seq(max(1L, W - K_AVG + 1L), W)
      pv <- tryCatch(predict(sp_fit, x = avg_pts)$y, error = function(e) NULL)
      if (!is.null(pv) && all(is.finite(pv)))
        beta_sp_seg[s, j] <- mean(pv)
    }
  }

  ## Step 3 — assign each firm its segment's beta (from last window month) ───
  seg_last <- seg_hist[, W]
  beta_out <- matrix(NA_real_, n_firms, p + 1L)
  for (i in seq_len(n_firms)) {
    s_i <- seg_last[i]
    if (!is.na(s_i) && s_i >= 1L && s_i <= N_SEG)
      beta_out[i, ] <- beta_sp_seg[s_i, ]
  }

  result <- list(beta        = beta_out,
                 seg         = seg_last,    # n-vector: segment at last window month
                 beta_sp_seg = beta_sp_seg, # N_SEG × (p+1) per-segment betas
                 beta_lm_seg = beta_lm_seg, # full N_SEG × W × (p+1) OLS history
                 t_end       = t_end,
                 strategy    = save_tag)

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

