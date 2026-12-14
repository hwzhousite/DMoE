##############################################################################
#  FlexTimewise.R  (auto-converted from src/realdata/FlexTimewise.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/factor15_script/estimators.R`, lines 428-640 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("FlexTimewise")`.

# ==== est_flex_timewise =====================================================

## ── est_flex_timewise ────────────────────────────────────────────────────────
#  Timewise FlexMix mixture-of-linear-regressions estimator.
#
#  Pipeline (mirrors est_seg_spline shape, but data-driven groups):
#
#    Step 1 — For each window month w in [1, W]:
#               Fit FlexMix (k = K_FLEX) on the cross-section
#                 y_w ~ X_w  (no intercept inside model; we add 1 column manually)
#               Extract:
#                 - beta_flex[k, w, ]  group regression coefficients (K × W × (p+1))
#                 - post_w[i, k]       firm × group posterior matrix
#                 - cls_w[i]           majority-posterior cluster id
#               If the fit collapses to fewer than K_FLEX components, pad the
#               extra rows with NA and continue (degenerate flag set).
#
#    Step 2 — Hungarian label alignment across w.
#               For each w >= 2, compute pairwise squared-L2 distance between
#               beta_flex[, w, ] (rows) and beta_flex[, w-1, ] (cols), solve the
#               linear assignment via clue::solve_LSAP, and permute group rows
#               (and posteriors) so labels match the previous month.
#               This fixes FlexMix's arbitrary label switching across time.
#
#    Step 3 — Causal rolling-mean history per group, then smoothing spline,
#               averaged over the last K_AVG window points.
#               → beta_sp[k, ]   (K_FLEX × (p+1))
#
#    Step 4 — Firm assignment at the last window month (w = W) via majority
#               posterior; each firm inherits its group's smoothed beta.
#
#  Parameters (via ...):
#    K_FLEX         number of mixture components       [default: 2L]
#    SPLINE_DF      integer or NULL (GCV)              [default: NULL]
#    SPLINE_MIN_OBS integer                            [default: 24L]
#    K_AVG          integer                            [default: 12L]
#    FLEX_MINPRIOR  FlexMix minimum prior              [default: 0.05]
#    FLEX_ITER_MAX  FlexMix EM iter cap                [default: 200L]
#    FLEX_NREP      stepFlexmix restarts (1 = no rep)  [default: 1L]
#    ALIGN_REF      "previous" (default) or "first"    [label-alignment anchor]
#' est_flex_timewise
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_FlexTimewise.R}) for the algorithm description.
#'
#' @param Y_hist See source (default in usage).
#' @param X_hist See source (default in usage).
#' @param t_end See source (default in usage).
#' @param K_FLEX See source (default in usage).
#' @param SPLINE_DF See source (default in usage).
#' @param SPLINE_MIN_OBS See source (default in usage).
#' @param K_AVG See source (default in usage).
#' @param FLEX_MINPRIOR See source (default in usage).
#' @param FLEX_ITER_MAX See source (default in usage).
#' @param FLEX_NREP See source (default in usage).
#' @param ALIGN_REF See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_flex_timewise <- function(Y_hist, X_hist, t_end,
                              K_FLEX         = 4L,
                              SPLINE_DF      = NULL,
                              SPLINE_MIN_OBS = 24L,
                              K_AVG          = 12L,
                              FLEX_MINPRIOR  = 0.05,
                              FLEX_ITER_MAX  = 200L,
                              FLEX_NREP      = 1L,
                              ALIGN_REF      = "previous",
                              save_dir       = NULL,
                              save_tag       = "flex_timewise",
                              ...) {

  if (!requireNamespace("flexmix", quietly = TRUE))
    stop("est_flex_timewise: package 'flexmix' is required")
  has_clue <- requireNamespace("clue", quietly = TRUE)

  n_firms <- nrow(Y_hist)
  W       <- ncol(Y_hist)
  p       <- dim(X_hist)[3]

  ## ── Step 1: per-window FlexMix fit ────────────────────────────────────────
  beta_flex   <- array(NA_real_, dim = c(K_FLEX, W, p + 1L))
  post_arr    <- array(NA_real_, dim = c(n_firms, W, K_FLEX))
  cls_hist    <- matrix(NA_integer_, n_firms, W)
  degenerate  <- logical(W)

  flex_ctrl <- methods::new("FLXcontrol",
                            iter.max  = FLEX_ITER_MAX,
                            minprior  = FLEX_MINPRIOR,
                            tolerance = 1e-5,
                            verbose   = 0L)

  for (w in seq_len(W)) {
    y_w <- Y_hist[, w]
    X_w <- X_hist[, w, ]
    ok  <- !is.na(y_w) & rowSums(is.na(X_w)) == 0
    if (sum(ok) < K_FLEX * (p + 2L)) next

    firm_idx <- which(ok)
    Xb_w     <- cbind(1, X_w[firm_idx, ])   # design matrix with intercept

    fit <- tryCatch({
      if (FLEX_NREP > 1L) {
        m_step <- flexmix::stepFlexmix(y_w[firm_idx] ~ Xb_w - 1,
                                       k = K_FLEX, nrep = FLEX_NREP,
                                       control = flex_ctrl, verbose = FALSE)
        flexmix::getModel(m_step, "BIC")
      } else {
        flexmix::flexmix(y_w[firm_idx] ~ Xb_w - 1,
                         k = K_FLEX, control = flex_ctrl)
      }
    }, error = function(e) NULL)

    if (is.null(fit)) next

    # Collapse to fewer components than requested → mark and skip cleanly
    k_eff <- ncol(fit@posterior$scaled)
    if (k_eff < K_FLEX) degenerate[w] <- TRUE

    # Coefficients: parameters() is a (p+2) × k_eff matrix
    # rows 1..(p+1) = regression coeffs (intercept + p slopes), last row = sigma
    par_w <- tryCatch(flexmix::parameters(fit), error = function(e) NULL)
    if (is.null(par_w)) next
    par_w <- as.matrix(par_w)
    if (nrow(par_w) < p + 1L) next   # malformed fit

    coef_w <- par_w[seq_len(p + 1L), , drop = FALSE]   # (p+1) × k_eff
    for (kk in seq_len(k_eff))
      if (all(is.finite(coef_w[, kk])))
        beta_flex[kk, w, ] <- coef_w[, kk]

    # Posteriors (n_obs × k_eff) — pad to K_FLEX columns
    post_w <- fit@posterior$scaled
    if (k_eff < K_FLEX) {
      pad <- matrix(0, nrow = nrow(post_w), ncol = K_FLEX - k_eff)
      post_w <- cbind(post_w, pad)
    }
    post_arr[firm_idx, w, ] <- post_w

    # Majority-posterior cluster
    cls_hist[firm_idx, w] <- max.col(post_w, ties.method = "first")
  }

  ## ── Step 2: Hungarian label alignment across w ────────────────────────────
  if (has_clue && W >= 2L) {
    # Find first non-degenerate w with all groups populated; use it as anchor
    is_full <- function(w) all(is.finite(beta_flex[, w, 1L]))
    anchor  <- which(vapply(seq_len(W), is_full, logical(1L)))[1L]
    if (!is.na(anchor)) {
      for (w in seq_len(W)) {
        if (w == anchor) next
        ref_w <- if (ALIGN_REF == "first") anchor else max(anchor, w - 1L)
        if (ref_w == w) next

        cur <- beta_flex[, w,    , drop = TRUE]   # K × (p+1)
        ref <- beta_flex[, ref_w, , drop = TRUE]  # K × (p+1)
        if (anyNA(cur) || anyNA(ref)) next

        # cost[i, j] = || cur[i, ] - ref[j, ] ||^2
        D <- as.matrix(dist(rbind(cur, ref)))[seq_len(K_FLEX),
                                              K_FLEX + seq_len(K_FLEX)]
        perm <- tryCatch(as.integer(clue::solve_LSAP(D ^ 2)),
                         error = function(e) NULL)
        if (is.null(perm)) next

        # Apply permutation: cur_aligned[perm[k], ] should match ref[k, ]
        # i.e., row k of cur → row perm[k] of aligned
        # equivalent: aligned[k, ] = cur[which(perm == k), ]
        inv_perm <- order(perm)
        beta_flex[, w, ] <- beta_flex[inv_perm, w, , drop = FALSE]
        post_arr[, w, ]  <- post_arr[, w, inv_perm, drop = FALSE]
        cls_w_old        <- cls_hist[, w]
        cls_hist[, w]    <- ifelse(is.na(cls_w_old), NA_integer_,
                                   match(cls_w_old, inv_perm))
      }
    }
  }

  ## ── Step 3: causal rolling-mean history + spline smoothing per group ─────
  beta_sp <- matrix(NA_real_, K_FLEX, p + 1L)

  for (kk in seq_len(K_FLEX)) {
    for (j in seq_len(p + 1L)) {
      raw_k <- beta_flex[kk, , j]

      rw_hist <- rep(NA_real_, W)
      for (w in seq_len(W)) {
        v <- raw_k[seq_len(w)]; v <- v[!is.na(v) & is.finite(v)]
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
        beta_sp[kk, j] <- mean(pv)
    }
  }

  ## ── Step 4: firm assignment at last window month (w = W) ──────────────────
  cls_last <- cls_hist[, W]
  beta_out <- matrix(NA_real_, n_firms, p + 1L)
  for (i in seq_len(n_firms)) {
    k_i <- cls_last[i]
    if (!is.na(k_i) && k_i >= 1L && k_i <= K_FLEX)
      beta_out[i, ] <- beta_sp[k_i, ]
  }

  result <- list(
    beta        = beta_out,
    cls         = cls_last,         # n-vector: cluster at last window month
    beta_sp     = beta_sp,          # K × (p+1) per-group smoothed beta
    beta_flex   = beta_flex,        # K × W × (p+1) raw flexmix history (aligned)
    cls_hist    = cls_hist,         # n × W full cluster history
    degenerate  = degenerate,       # length-W logical
    K_FLEX      = K_FLEX,
    t_end       = t_end,
    strategy    = save_tag
  )

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

