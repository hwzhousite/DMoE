suppressPackageStartupMessages({library(DMOE)})
args <- commandArgs(TRUE); which <- args[1]; iters <- as.integer(args[2])
if (which == "sim") {
  set.seed(1); n <- 60; m <- 30; p <- 3
  X <- array(rnorm(n*m*p), c(n, m, p)); X[, , 1] <- 1
  g <- rep(1:2, each = n/2); tt <- seq(0, 1, length.out = m)
  Y <- t(sapply(1:n, function(i) X[i, , 2] * (if (g[i] == 1) sin(2*pi*tt) else -sin(2*pi*tt)) + 0.5*tt))
  Y <- Y + rnorm(n*m, sd = .3); Y[sample(n*m, 100)] <- NA; X[cbind(sample(n, 20), sample(m, 20), 3)] <- NA
  Z <- array(1, c(n, m, 1))
  args_ <- list(Y = Y, X = X, Z = Z, K = 3L, df_init = 6L, lambda_f = 0.3, fuse_thr = 0.1, min_duration = 3L, max_iter = iters, verbose = FALSE)
} else {
  w <- readRDS("win601.rds"); Z <- array(1, c(dim(w$Y), 1))
  args_ <- list(Y = w$Y, X = w$X, Z = Z, K = 3L, df_init = 8L, lambda = 1e-4, lambda_f = 0.3, lambda_z = 1e-4, h = 1, delta_w = 3L, fuse_thr = 0.1, min_duration = 6L, rho = 1, max_admm = 100L, tol_admm = 1e-4, max_iter = iters, tol = 1e-4, verbose = FALSE)
}
t1 <- system.time(a <- suppressWarnings(do.call(adaptive_fusion_em, args_)))[["elapsed"]]
t2 <- system.time(b <- suppressWarnings(do.call(adaptive_fusion_em_fast, args_)))[["elapsed"]]
md <- function(x, y) max(abs(x - y), na.rm = TRUE)
cat(sprintf("%s iters=%d  time orig %.1fs fast %.1fs\n", which, iters, t1, t2))
cat(sprintf("max|dGamma| %.2e  max|dpsi| %.2e  dloglik %.2e  max|dalpha| %.2e  max|dsigma2| %.2e  q %d/%d  same NA psi %s  same groups %s\n",
  md(a$Gamma, b$Gamma), md(a$psi, b$psi), a$loglik - b$loglik, md(a$alpha, b$alpha), md(a$sigma2, b$sigma2),
  ncol(a$B), ncol(b$B), identical(is.na(a$psi), is.na(b$psi)), identical(a$group_matrix, b$group_matrix)))
