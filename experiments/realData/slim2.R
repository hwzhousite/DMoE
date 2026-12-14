# For each finished strategy: recompute the decile portfolios of the SAME forecasts
# (beta_arr) on raw, unwinsorised CRSP returns (crsp_origin.rds, matched by permno),
# then drop beta_arr and save a slim copy. Uses portfolio() from 03 verbatim.
suppressPackageStartupMessages({library(DMOE); library(DMOEtools)})
source_rmd("03_backtest_framework.Rmd")
w <- readRDS("/mnt/user-data/uploads/Dec28 Empirical/crsp_wide.rds")
o <- readRDS("/mnt/user-data/uploads/Empirical/crsp_origin.rds")
i <- match(w$permnos, o$permnos)
Yraw <- o$Y[i, ]; MVraw <- o$X[i, , which(o$chars == "MV")]; rm(o); invisible(gc())
for (s in commandArgs(TRUE)) {
  r <- readRDS(file.path("results/strategies", paste0(s, ".rds")))
  pe <- pv <- matrix(NA_real_, ncol(w$Y), 10)
  for (t in r$eval_idx) {
    b <- r$beta_arr[, t, ]; X_t <- w$X[, t, ]; y <- Yraw[, t]
    ok <- !is.na(y) & rowSums(is.na(X_t)) == 0 & rowSums(!is.finite(b)) == 0
    if (sum(ok) < 20) next
    yh <- rowSums(cbind(1, X_t[ok, ]) * b[ok, ])
    pe[t, ] <- portfolio(yh, y[ok])
    m <- exp(MVraw[ok, t]); m[!is.finite(m) | m <= 0] <- NA
    pv[t, ] <- portfolio(yh, y[ok], m)
  }
  r$raw <- list(pf_eq = pe, pf_vw = pv,
                HL_eq = pe[r$eval_idx, 1] - pe[r$eval_idx, 10],
                HL_vw = pv[r$eval_idx, 1] - pv[r$eval_idx, 10])
  if (s %in% c("afem", "afem2", "afem2_full", "afem2_full_w120")) {
    r$beta_groups <- lapply(r$eval_idx, function(t) {
      b <- r$beta_arr[, t, ]; unique(b[stats::complete.cases(b), , drop = FALSE]) })
  } else r$seg_mat <- NULL
  r$beta_arr <- NULL
  saveRDS(r, file.path("results/slim", paste0(s, ".rds")))
  cat(sprintf("%s: winsorised EW %.3f VW %.3f | raw EW %.3f VW %.3f\n", s,
              r$sharpe_eq, r$sharpe_vw, sharpe_ann(r$raw$HL_eq), sharpe_ann(r$raw$HL_vw)))
  rm(r); invisible(gc())
}
