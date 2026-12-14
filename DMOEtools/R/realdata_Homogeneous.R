##############################################################################
#  Homogeneous.R  (auto-converted from src/realdata/Homogeneous.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator. Source: `NIPS2026/Empirical/estimators.R`, lines 43-78 (verbatim). Depends on
# `utils_realdata.Rmd`; load with `load_realdata_methods("Homogeneous")`.

# ==== est_homogeneous =======================================================

## ── est_homogeneous ──────────────────────────────────────────────────────────
#  Pooled cross-sectional OLS at each window month w, then causal rolling mean.
#  Returns a single (p+1) vector broadcast to all firms.
#' est_homogeneous
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_Homogeneous.R}) for the algorithm description.
#'
#' @param Y_hist See source (default in usage).
#' @param X_hist See source (default in usage).
#' @param t_end See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_homogeneous <- function(Y_hist, X_hist, t_end,
                            save_dir = NULL,
                            save_tag = "homogeneous",
                            ...) {
  W <- ncol(Y_hist); p <- dim(X_hist)[3]
  beta_lm <- matrix(NA_real_, W, p + 1L)

  for (w in seq_len(W)) {
    y_w <- Y_hist[, w];  X_w <- X_hist[, w, ]
    ok  <- !is.na(y_w) & rowSums(is.na(X_w)) == 0
    if (sum(ok) < p + 2L) next
    fit <- tryCatch(lm.fit(cbind(1, X_w[ok, ]), y_w[ok]), error = function(e) NULL)
    if (!is.null(fit) && all(is.finite(coef(fit))))
      beta_lm[w, ] <- coef(fit)
  }

  valid <- beta_lm[!is.na(beta_lm[, 1]), , drop = FALSE]
  if (nrow(valid) == 0) {
    result <- list(beta = rep(NA_real_, p + 1L),
                   beta_lm = beta_lm,
                   t_end = t_end,
                   strategy = save_tag)
  } else {
    result <- list(beta = colMeans(valid),
                   beta_lm = beta_lm,
                   t_end = t_end,
                   strategy = save_tag)
  }

  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}

