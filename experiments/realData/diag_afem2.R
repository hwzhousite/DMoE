# Diagnostic: same AFEM2 fits, but every firm gets the firm-average of the group
# coefficients (no group assignment). Separates slope quality from assignment.
suppressPackageStartupMessages({library(DMOE); library(DMOEtools)})
source_rmd("03_backtest_framework.Rmd")
w <- readRDS("/mnt/user-data/uploads/Dec28 Empirical/crsp_wide.rds")
mv <- readRDS("crsp_origin_MV_only.rds"); MV <- mv$X[match(w$permnos, mv$permnos), , 1]
s_name <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "afem2"
r <- readRDS(file.path("results/strategies", paste0(s_name, ".rds")))
out <- list()
for (mode in c("assigned", "pooled")) {
  hl <- hv <- rep(NA_real_, length(r$eval_idx))
  for (j in seq_along(r$eval_idx)) {
    t <- r$eval_idx[j]; b <- r$beta_arr[, t, ]
    okb <- stats::complete.cases(b)
    if (mode == "pooled") b <- matrix(colMeans(b[okb, , drop = FALSE]), nrow(b), ncol(b), byrow = TRUE)
    y <- w$Y[, t]; X <- w$X[, t, ]
    ok <- !is.na(y) & rowSums(is.na(X)) == 0 & okb
    yh <- rowSums(cbind(1, X[ok, ]) * b[ok, ])
    pe <- portfolio(yh, y[ok]); m <- exp(MV[ok, t]); m[!is.finite(m)] <- NA
    pv <- portfolio(yh, y[ok], m); hl[j] <- pe[1] - pe[10]; hv[j] <- pv[1] - pv[10]
  }
  out[[mode]] <- c(EW = sharpe_ann(hl), VW = sharpe_ann(hv))
}
print(do.call(rbind, out))
saveRDS(do.call(rbind, out), sprintf("results/%s_pooled_diag.rds", s_name))
