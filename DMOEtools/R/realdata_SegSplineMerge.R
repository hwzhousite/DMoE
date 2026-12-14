##############################################################################
#  SegSplineMerge.R  (auto-converted from src/realdata/SegSplineMerge.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/estimators.R`, lines 204-426 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("SegSplineMerge")`.

# ==== est_seg_spline_merge ==================================================

## ── est_seg_spline_merge ─────────────────────────────────────────────────────
#  Five-step pipeline:
#
#    Step 1 — Segment firms using MV at the LAST window month only (t-1).
#             One segmentation, fixed for all subsequent steps.
#
#    Step 2 — For each month w in [1, W], fit per-segment OLS using the
#             segment assignments from Step 1.
#             → beta_lm_seg[s, w, ]  (N_SEG × W × (p+1))
#
#    Step 3 — Build causal rolling-mean history for each (s, j):
#             rw_hist[w] = mean(beta_lm_seg[s, 1..w, j])
#
#    Step 4 — Fit smoothing spline on rw_hist, evaluate at last K_AVG points,
#             average → beta_sp_seg[s, j]  (N_SEG × (p+1))
#
#    Step 5 — Adaptive fusion: pairwise L2 threshold across all segment pairs.
#             Scale-adaptive tau = TAU_REL × mean_s(||beta_sp_seg[s,]||_2).
#             MERGE_ITER sweeps; union-find tracks merged groups.
#             → beta_fused[s, j]  (N_SEG × (p+1))
#
#    Prediction — assign each firm its segment's fused beta.
#
#  Parameters (via ...):
#    MV_hist        n × W  log-MV (required for segmentation)
#    SIZE_BREAKS    quantile cut-points  [default: deciles]
#    SPLINE_DF      integer or NULL (GCV)
#    SPLINE_MIN_OBS integer              [default: 24L]
#    K_AVG          integer              [default: 12L]
#    exchcd_hist    n × W exchange codes [optional NYSE filter]
#    TAU_REL        numeric              [default: 0.3]
#    MERGE_ITER     integer              [default: 3L]
#' est_seg_spline_merge
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_SegSplineMerge.R}) for the algorithm description.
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
#' @param TAU_REL See source (default in usage).
#' @param MERGE_ITER See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_seg_spline_merge <- function(Y_hist, X_hist, t_end,
                                 MV_hist        = NULL,
                                 SIZE_BREAKS    = seq(0.10, 0.90, by = 0.10),
                                 SPLINE_DF      = NULL,
                                 SPLINE_MIN_OBS = 24L,
                                 K_AVG          = 12L,
                                 exchcd_hist    = NULL,
                                 TAU_REL        = 0.3,
                                 MERGE_ITER     = 3L,
                                 save_dir       = NULL,
                                 save_tag       = "seg_spline_merge",
                                 ...) {

  n_firms <- nrow(Y_hist)
  W       <- ncol(Y_hist)
  p       <- dim(X_hist)[3]
  N_SEG   <- length(SIZE_BREAKS) + 1L

  ## ── Step 1: segment firms using MV at the LAST window month (w = W) ───────
  mv_last   <- if (!is.null(MV_hist)) MV_hist[, W] else NULL
  seg_fixed <- rep(1L, n_firms)   # fallback: single segment

  if (!is.null(mv_last)) {
    ok_mv <- !is.na(mv_last) & is.finite(mv_last)
    if (sum(ok_mv) >= 10L) {
      if (!is.null(exchcd_hist)) {
        ex_last <- exchcd_hist[, W]
        ref_mv  <- mv_last[ok_mv & !is.na(ex_last) & ex_last == 1L]
        if (length(ref_mv) < 10L) ref_mv <- mv_last[ok_mv]
      } else {
        ref_mv <- mv_last[ok_mv]
      }
      brk <- quantile(ref_mv, probs = SIZE_BREAKS, na.rm = TRUE)
      seg_fixed[ok_mv]  <- as.integer(cut(mv_last[ok_mv],
                                           breaks = c(-Inf, brk, Inf),
                                           labels = FALSE, right = TRUE))
      seg_fixed[!ok_mv] <- NA_integer_
    }
  }

  ## ── Step 2: per-segment OLS at each window month w ────────────────────────
  beta_lm_seg <- array(NA_real_, dim = c(N_SEG, W, p + 1L))

  for (w in seq_len(W)) {
    y_w  <- Y_hist[, w];  X_w <- X_hist[, w, ]
    ok   <- !is.na(y_w) & rowSums(is.na(X_w)) == 0 & !is.na(seg_fixed)

    for (s in seq_len(N_SEG)) {
      idx_s <- which(ok & seg_fixed == s)
      if (length(idx_s) < p + 2L) next
      fit_s <- tryCatch(
        lm.fit(cbind(1, X_w[idx_s, ]), y_w[idx_s]),
        error = function(e) NULL
      )
      if (!is.null(fit_s) && all(is.finite(coef(fit_s))))
        beta_lm_seg[s, w, ] <- coef(fit_s)
    }
  }

  ## ── Step 3: causal rolling-mean history for each (s, j) ───────────────────
  ## rw_hist[w] = mean of beta_lm_seg[s, 1..w, j] (non-NA values only)
  rw_seg <- array(NA_real_, dim = c(N_SEG, W, p + 1L))

  for (s in seq_len(N_SEG)) {
    for (j in seq_len(p + 1L)) {
      raw_s <- beta_lm_seg[s, , j]
      for (w in seq_len(W)) {
        v <- raw_s[seq_len(w)]; v <- v[!is.na(v) & is.finite(v)]
        if (length(v) > 0L) rw_seg[s, w, j] <- mean(v)
      }
    }
  }

  ## ── Step 4: fit spline per segment (store sp_list, NOT yet averaged) ────────
  ## The K_AVG averaging is deferred to AFTER fusion so that merged groups
  ## pool their spline fits before computing the final beta estimate.
  sp_list <- vector("list", N_SEG * (p + 1L))   # flat list: index = (s-1)*(p+1)+j

  beta_sp_pt <- matrix(NA_real_, N_SEG, p + 1L)  # endpoint (x=W) for fusion criterion

  for (s in seq_len(N_SEG)) {
    for (j in seq_len(p + 1L)) {
      rw_hist <- rw_seg[s, , j]
      ok_h    <- which(!is.na(rw_hist) & is.finite(rw_hist))
      if (length(ok_h) < SPLINE_MIN_OBS) next

      sp_fit <- tryCatch({
        if (is.null(SPLINE_DF))
          smooth.spline(x = ok_h, y = rw_hist[ok_h], cv = FALSE)
        else
          smooth.spline(x = ok_h, y = rw_hist[ok_h],
                        df = min(SPLINE_DF, length(ok_h) - 1L))
      }, error = function(e) NULL)
      if (is.null(sp_fit)) next

      sp_list[[(s - 1L) * (p + 1L) + j]] <- sp_fit

      # Point estimate at x = W used only to determine fusion
      pv_pt <- tryCatch(predict(sp_fit, x = W)$y, error = function(e) NULL)
      if (!is.null(pv_pt) && is.finite(pv_pt))
        beta_sp_pt[s, j] <- pv_pt
    }
  }

  ## ── Step 5: adaptive fusion on spline endpoint values ─────────────────────
  labels <- seq_len(N_SEG)

  find_root <- function(lbl, s) {
    while (lbl[s] != s) s <- lbl[s]
    s
  }

  norms     <- apply(beta_sp_pt, 1, function(b) sqrt(sum(b^2, na.rm = TRUE)))
  mean_norm <- mean(norms[is.finite(norms)])
  tau       <- TAU_REL * max(mean_norm, 1e-8)

  for (iter in seq_len(MERGE_ITER)) {
    for (s1 in seq_len(N_SEG - 1L)) {
      for (s2 in (s1 + 1L):N_SEG) {
        b1 <- beta_sp_pt[s1, ];  b2 <- beta_sp_pt[s2, ]
        if (anyNA(b1) || anyNA(b2)) next
        d <- sqrt(sum((b1 - b2)^2))
        if (d < 1e-12) next
        if (d < tau) {
          pooled <- 0.5 * (b1 + b2)
          beta_sp_pt[s1, ] <- pooled
          beta_sp_pt[s2, ] <- pooled
          r1 <- find_root(labels, s1); r2 <- find_root(labels, s2)
          if (r1 != r2) labels[labels == r2] <- r1
        } else {
          frac  <- min(0.5, tau / (2 * d))
          delta <- (b2 - b1) * frac
          beta_sp_pt[s1, ] <- b1 + delta
          beta_sp_pt[s2, ] <- b2 - delta
        }
      }
    }
  }

  K_eff <- length(unique(labels))

  ## ── K_AVG averaging after fusion: pool splines within each merged group ────
  ## For each merged group g, collect spline fits from all segments in g,
  ## predict each over avg_pts, and average across both segments and points.
  avg_pts    <- seq(max(1L, W - K_AVG + 1L), W)
  beta_fused <- matrix(NA_real_, N_SEG, p + 1L)

  for (g in unique(labels)) {
    segs_g <- which(labels == g)   # segments in this merged group

    for (j in seq_len(p + 1L)) {
      # Collect predictions from all valid splines in the group
      all_pv <- unlist(lapply(segs_g, function(s) {
        sp <- sp_list[[(s - 1L) * (p + 1L) + j]]
        if (is.null(sp)) return(NULL)
        pv <- tryCatch(predict(sp, x = avg_pts)$y, error = function(e) NULL)
        if (!is.null(pv) && all(is.finite(pv))) pv else NULL
      }))

      if (length(all_pv) > 0L) {
        beta_val <- mean(all_pv)      # average over K_AVG points AND merged segs
        for (s in segs_g) beta_fused[s, j] <- beta_val
      }
    }
  }

  ## ── Prediction: assign each firm its fused segment beta ───────────────────
  beta_out <- matrix(NA_real_, n_firms, p + 1L)
  for (i in seq_len(n_firms)) {
    s_i <- seg_fixed[i]
    if (!is.na(s_i) && s_i >= 1L && s_i <= N_SEG)
      beta_out[i, ] <- beta_fused[s_i, ]
  }

  result <- list(
    beta        = beta_out,
    seg         = seg_fixed,    # n-vector: segment assignments (compatible with seg_mat)
    K_eff       = K_eff,
    labels      = labels,
    beta_fused  = beta_fused,
    beta_sp_pt  = beta_sp_pt,   # pre-fusion endpoint estimates
    beta_lm_seg = beta_lm_seg,  # full N_SEG × W × (p+1) OLS history
    tau         = tau,
    t_end       = t_end,
    strategy    = save_tag
  )

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

