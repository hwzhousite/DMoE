# Compare every method in the installed DMOE + DMOEtools packages with the same method
# sourced from src_R/, on a small simulated panel, with identical seeds.
# Usage (from EM/):  Rscript DMOEtools/tools/check_vs_src_R.R src_R
args <- commandArgs(trailingOnly = TRUE)
SRC <- normalizePath(if (length(args)) args[1] else "src_R")
suppressPackageStartupMessages({ library(splines); library(flexmix); library(mclust); library(clue) })
library(DMOE); library(DMOEtools)

old <- new.env()
for (f in c("utils_baseline.R", setdiff(list.files(SRC, "\\.R$"), c("utils_baseline.R", "load_src.R"))))
  sys.source(file.path(SRC, f), envir = old, keep.source = FALSE)
for (f in list.files(file.path(SRC, "realdata"), "\\.R$", full.names = TRUE))
  sys.source(f, envir = old, keep.source = FALSE)

set.seed(1)
n <- 40; m <- 24; p <- 2; K <- 2L
tt <- seq(0, 1, length.out = m)
G  <- array(0, c(K, m, p)); G[1, , 1] <- sin(2 * pi * tt); G[2, , 1] <- -sin(2 * pi * tt)
G[, , 2] <- 0.5
grp <- rep(1:K, length.out = n)
X <- array(rnorm(n * m * p), c(n, m, p)); X[, , 2] <- 1
Y <- matrix(NA_real_, n, m)
for (i in 1:n) for (t in 1:m) Y[i, t] <- sum(X[i, t, ] * G[grp[i], t, ]) + rnorm(1, sd = 0.3)
Y[sample(length(Y), 20)] <- NA

calls <- list(
  AFEM             = quote(adaptive_fusion_em(Y, X, NULL, K = K, max_iter = 5L)),
  FlexMix          = quote(fit_flexmix(Y, X, NULL, K = K, df = 6L, n_start = 1L)),
  FlexTimewise     = quote(fit_flex_timewise(Y, X, NULL, K = K)),
  IndivSpline      = quote(fit_indiv_spline(Y, X, NULL, K = K, df = 6L)),
  RegionalSpline   = quote(fit_regional_spline(Y, X, NULL, K = K, df = 6L)),
  IndivSplineFV    = quote(fit_indiv_spline_fv(Y, X, NULL, K = K, df = 6L)),
  RegionalSplineFV = quote(fit_regional_spline_fv(Y, X, NULL, K = K, df = 6L)),
  HetRegL1         = quote(fit_het_reg_l1(Y, X, NULL, K = K, lambda_r = 0.5)),
  KernelPilot      = quote(fit_kernel_pilot(Y, X, NULL, K = K, h = 0.25, lambda_r = 1e-3)),
  RollingWindow    = quote(fit_rolling_window(Y, X, NULL, K = K)),
  GFE_tv           = quote(fit_gfe_tv(Y, X, NULL, K = K)),
  GFE_break        = quote(fit_gfe_break(Y, X, NULL, K = K))
)
# real-data estimators: Y_hist n x T, X_hist n x T x p
Xh <- X; Xh[, , 2] <- rnorm(n * m)
rcalls <- list(
  est_Homogeneous    = quote(est_homogeneous(Y, Xh, m + 1L)),
  est_SegSpline      = quote(est_seg_spline(Y, Xh, m + 1L)),
  est_SegSplineMerge = quote(est_seg_spline_merge(Y, Xh, m + 1L)),
  est_IndivSpline    = quote(est_indiv_spline(Y, Xh, m + 1L)),
  est_IndivSplineFV  = quote(est_indiv_spline_fv(Y, Xh, m + 1L)),
  est_FlexTimewise   = quote(est_flex_timewise(Y, Xh, m + 1L)),
  est_AFEM           = quote(est_afem(Y, Xh, m + 1L, N_FIT = 30L, MIN_OBS = 12L,
                                      AFEM_ARGS = list(max_iter = 3L)))
)

strip <- function(x) {   # drop timings / fitted S4 objects before comparing
  if (is.list(x)) { x <- x[!names(x) %in% c("time_sec", "time", "fit", "elapsed")]; lapply(x, strip) } else x
}
run <- function(cl, env) { set.seed(123); tryCatch(eval(cl, env), error = function(e) paste("ERROR:", conditionMessage(e))) }
pkg_env <- list2env(list(Y = Y, X = X, Xh = Xh, K = K, m = m), parent = asNamespace("DMOEtools"))
old_env <- list2env(list(Y = Y, X = X, Xh = Xh, K = K, m = m), parent = old)
res <- c()
for (nm in names(c(calls, rcalls))) {
  cl <- c(calls, rcalls)[[nm]]
  a <- suppressWarnings(run(cl, old_env)); b <- suppressWarnings(run(cl, pkg_env))
  ok <- isTRUE(all.equal(strip(a), strip(b), check.attributes = FALSE))
  err <- if (is.character(a) && length(a) == 1 && startsWith(a, "ERROR")) paste0(" (both: ", substr(a, 1, 70), ")") else ""
  cat(sprintf("%-18s %s%s\n", nm, if (ok) "identical" else "DIFFERENT", err))
  res[nm] <- ok
}
cat(sprintf("\n%d / %d methods give identical output\n", sum(res), length(res)))
