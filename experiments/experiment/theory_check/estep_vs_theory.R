# Numerical check of the E-step theory (Section 5 of the paper) on the six
# simulation cases. Run from experiment/theory_check/:
#   Rscript estep_vs_theory.R [n_cores]
# Uses the data generator, AFEM settings and metrics of the case files
# ../scenarios/0X_*.Rmd (same seeds as the paper, base_seed = 2026), so the
# data sets are exactly those of the main simulation.
#
# Part 1 (oracle classifier, no fitting): for delta in DELTAS, the classifier
#   (eq. theory-classifier) at the TRUE parameters with equal weights pi.
#   Per unit-period: A_it = min_{k not in E_it} A_it,k, the bound of
#   Prop. 2(ii) summed over k, the exact Gaussian error for K = 2, and the
#   error indicator 1{g_hat not in E_it}. Split by (i, t) in S_delta or not.
# Part 2 (AFEM at its fitted parameters): AFEM is refitted with
#   delta in DELTAS_FIT; for each fit the hard labels are compared with the
#   truth (error = label not indistinguishable from the true one at t), and
#   the Prop. 2(i) margin condition and bound are evaluated at the fitted
#   curves.
# Writes results/oracle_unit.rds (binned), results/summary_oracle.csv,
#   results/summary_afem.csv.
suppressPackageStartupMessages({
  library(DMOE); library(DMOEtools); library(splines); library(parallel)
  library(flexmix); library(mclust); library(clue); library(knitr)
})
args <- commandArgs(TRUE)
N_CORES <- if (length(args)) as.integer(args[1]) else 2L
CASES <- c("01_crossing", "02_crossing3", "03_merging", "04_sequential_merge",
           "05_branching", "06_merge_branch")
EXCH <- c(0, 0.20); REPS <- 1:5
DELTAS <- c(1, 2, 3, 4, 5, 6); DELTAS_FIT <- c(1, 2, 3, 5)
dir.create(file.path("results", "jobs"), showWarnings = FALSE, recursive = TRUE)

load_case <- function(case) {
  tf <- tempfile(fileext = ".R")
  knitr::purl(file.path("..", "scenarios", paste0(case, ".Rmd")), output = tf,
              quiet = TRUE, documentation = 0)
  code <- readLines(tf); code <- code[seq_len(grep("^N <- params\\$n", code)[1] - 1L)]
  code <- code[!grepl("^knitr::opts_chunk", code)]
  env <- new.env()
  env$params <- list(n = 100, m = 40, p = 3, sigma = 1, reps = 5,
                     exchange_vals = c(0, .02, .05, .1, .2), base_seed = 2026,
                     K_thr = 0.2, methods = NULL, n_cores = 1, rerun = FALSE)
  pdf(NULL); on.exit(dev.off())
  eval(parse(text = code), envir = env)
  env$N <- 100; env$M <- 40; env$K <- env$K_TRUE
  env
}

# Kernel weights, as in E_step(): lags -L..L with L = ceil(delta) - 1
kern <- function(delta) {
  L <- if (delta > 0) max(0L, as.integer(ceiling(delta)) - 1L) else 0L
  list(L = L, w = epan_kernel(-L:L, delta))
}

# Per unit-period quantities of the oracle classifier
oracle_unit <- function(dat, delta, sigma = 1) {
  Y <- dat$Y; X <- dat$X; G <- dat$G; tg <- dat$true_groups
  n <- nrow(Y); m <- ncol(Y); K <- dim(G)[1]
  if (!is.matrix(tg)) tg <- matrix(tg, n, m)
  mu <- array(0, c(n, m, K))
  for (k in seq_len(K)) for (j in seq_len(dim(X)[3]))
    mu[, , k] <- mu[, , k] + X[, , j] * rep(G[k, , j], each = n)
  kw <- kern(delta); L <- kw$L
  score <- array(0, c(n, m, K))
  for (k in seq_len(K)) {
    sq <- (Y - mu[, , k])^2
    for (lag in -L:L) {
      s_idx <- seq_len(m) - lag; ok <- s_idx >= 1 & s_idx <= m
      score[, ok, k] <- score[, ok, k] - kw$w[lag + L + 1] * sq[, s_idx[ok]] / (2 * sigma^2)
    }
  }
  ghat <- apply(score, c(1, 2), which.max)
  same <- function(a, b, t) {                       # gamma_a == gamma_b on window
    s <- max(1, t - L):min(m, t + L); all(abs(G[a, s, ] - G[b, s, ]) < 1e-9)
  }
  E <- array(FALSE, c(K, K, m))
  for (t in seq_len(m)) for (a in seq_len(K)) for (b in seq_len(K)) E[a, b, t] <- same(a, b, t)
  out <- vector("list", m)
  for (t in seq_len(m)) {
    s <- max(1, t - L):min(m, t + L); w <- kw$w[s - t + L + 1]
    k0 <- tg[, t]
    inS <- apply(tg[, s, drop = FALSE] == k0, 1, all)
    A <- matrix(Inf, n, K); A2 <- matrix(Inf, n, K)
    for (k in seq_len(K)) {
      dk <- mu[, s, k, drop = FALSE][, , 1] - mu[cbind(rep(1:n, length(s)), rep(s, each = n), rep(k0, length(s)))]
      dk <- matrix(dk, n, length(s))
      A[, k]  <- as.vector(dk^2 %*% w)
      A2[, k] <- as.vector(dk^2 %*% w^2)
      idx <- E[cbind(k0, k, t)]
      A[idx, k] <- Inf; A2[idx, k] <- Inf
    }
    bound <- pmin(1, rowSums(exp(-A / (8 * sigma^2))))
    exact <- rowSums(ifelse(is.finite(A), pnorm(-A / (2 * sigma * sqrt(A2))), 0))
    err <- !E[cbind(k0, ghat[, t], t)]
    out[[t]] <- data.frame(t = t, inS = inS, A = apply(A, 1, min), bound = bound,
                           exact = pmin(1, exact), err = err)
  }
  do.call(rbind, out)
}

# AFEM at fitted parameters
afem_unit <- function(env, dat, delta, sigma = 1) {
  prm <- env$AFEM_CFG; prm$delta <- delta
  t0 <- proc.time()[[3]]
  fit <- do.call(adaptive_fusion_em_fast, c(list(Y = dat$Y, X = dat$X, Z = dat$Z, K = env$K_TRUE), prm))
  cpu <- proc.time()[[3]] - t0
  fit <- env$adapt_fit(fit, dat, "AFEM")
  ga <- env$measure_gamma_RMSE(fit, dat, return_perm = TRUE)
  G <- dat$G; Gt <- fit$Gamma; tg <- dat$true_groups
  n <- nrow(dat$Y); m <- ncol(dat$Y); K <- dim(G)[1]
  if (!is.matrix(tg)) tg <- matrix(tg, n, m)
  gm <- fit$group_matrix
  # Fitted curves are matched to true curves PERIOD BY PERIOD (the theory
  # compares the working curve of label k with gamma_k at each s; a global
  # permutation would count a swap of curve identities at a crossing as
  # misclassification of every later unit-period).
  perms <- env$.all_perms(K)
  perm_t <- sapply(seq_len(m), function(t) {
    cost <- vapply(perms, function(pp) sum((Gt[, t, ] - G[pp, t, ])^2), 0)
    perms[[which.min(cost)]]
  })                                                  # K x m: fitted a -> true perm_t[a, t]
  perm_t <- matrix(perm_t, nrow = K)
  lab <- matrix(NA_integer_, n, m)
  for (t in seq_len(m)) lab[, t] <- perm_t[gm[, t], t]
  eqt <- function(a, b, t) sqrt(sum((G[a, t, ] - G[b, t, ])^2)) < 1e-9
  err <- matrix(FALSE, n, m)
  for (t in seq_len(m)) err[, t] <- !mapply(function(a, b) eqt(a, b, t), lab[, t], tg[, t])
  # Prop 2(i) at the fitted curves: b, A-tilde, c_pi
  Gf <- Gt; pim0 <- fit$pi_vec; if (!is.matrix(pim0)) pim0 <- matrix(pim0, K, m)
  pim <- pim0
  for (t in seq_len(m)) {                            # fitted curve / weight of TRUE group k
    inv <- integer(K); inv[perm_t[, t]] <- seq_len(K)
    Gf[, t, ] <- Gt[inv, t, ]; pim[, t] <- pim0[inv, t]
  }
  mu <- mut <- array(0, c(n, m, K))
  for (k in seq_len(K)) for (j in seq_len(dim(dat$X)[3])) {
    mu[, , k]  <- mu[, , k]  + dat$X[, , j] * rep(G[k, , j], each = n)
    mut[, , k] <- mut[, , k] + dat$X[, , j] * rep(Gf[k, , j], each = n)
  }
  s2 <- mean(fit$sigma2)
  kw <- kern(delta); L <- kw$L
  cond <- bnd <- inS <- matrix(NA, n, m)
  for (t in seq_len(m)) {
    s <- max(1, t - L):min(m, t + L); w <- kw$w[s - t + L + 1]; Om <- sum(w)
    k0 <- tg[, t]
    inS[, t] <- apply(tg[, s, drop = FALSE] == k0, 1, all)
    b <- apply(abs(mut[, s, , drop = FALSE] - mu[, s, , drop = FALSE]), 1, max)
    cpi <- max(0, max(log(pim[, t])) - min(log(pim[, t])))   # crude upper bound of c_pi
    Am <- rep(Inf, n)
    for (k in seq_len(K)) {
      dk <- matrix(mut[, s, k], n, length(s)) -
            matrix(mut[cbind(rep(1:n, length(s)), rep(s, each = n), rep(k0, length(s)))], n, length(s))
      Ak <- as.vector(dk^2 %*% w)
      dist_true <- vapply(seq_len(n), function(i) all(abs(G[k, s, ] - G[k0[i], s, ]) < 1e-9), TRUE)
      Ak[dist_true] <- Inf
      Am <- pmin(Am, Ak)
    }
    cond[, t] <- is.finite(Am) & Am >= pmax(64 * b^2 * Om, 8 * s2 * cpi)
    bnd[, t] <- ifelse(is.finite(Am), pmin(1, (K - 1) * exp(-Am / (32 * sigma^2))), 0)
  }
  data.frame(delta = delta, beta_RMSE = env$measure_beta_RMSE(fit, dat),
             gamma_RMSE = ga$rmse, ARI_t = env$measure_ari_t(fit, dat),
             MCR = mean(err), MCR_S = mean(err[inS]), MCR_notS = mean(err[!inS]),
             share_S = mean(inS), cond_share = mean(cond[inS], na.rm = TRUE),
             bound_cond = mean(bnd[inS & cond]), err_cond = mean(err[inS & cond]),
             cpu = cpu)
}

jobs <- expand.grid(case = CASES, exchange = EXCH, rep = REPS, stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(j) {
  cs <- jobs$case[j]; ex <- jobs$exchange[j]; rp <- jobs$rep[j]
  jf <- file.path("results", "jobs", sprintf("%s_%g_%d.rds", cs, ex, rp))
  if (file.exists(jf)) return(readRDS(jf))          # per-job cache
  env <- load_case(cs); dat <- env$make_data(ex, rp)
  orc <- do.call(rbind, lapply(DELTAS, function(d) cbind(delta = d, oracle_unit(dat, d))))
  orc_sum <- do.call(rbind, lapply(split(orc, orc$delta), function(x) data.frame(
    delta = x$delta[1], share_S = mean(x$inS),
    err_S = mean(x$err[x$inS]), bound_S = mean(x$bound[x$inS]), exact_S = mean(x$exact[x$inS]),
    err_notS = if (any(!x$inS)) mean(x$err[!x$inS]) else NA_real_,
    err_all = mean(x$err))))
  orc$Abin <- cut(orc$A, c(-Inf, 0, 2^(-2:8), Inf))
  orc_bin <- aggregate(cbind(err, bound, exact, n = 1) ~ delta + Abin + inS, orc, sum)
  af <- do.call(rbind, lapply(DELTAS_FIT, function(d)
    tryCatch(afem_unit(env, dat, d), error = function(e) NULL)))
  meta <- data.frame(case = cs, traj = env$TRAJ, K = env$K_TRUE, exchange = ex, rep = rp)
  out <- list(orc_sum = cbind(meta, orc_sum), orc_bin = cbind(meta, orc_bin),
              afem = if (!is.null(af)) cbind(meta, af))
  saveRDS(out, jf)
  out
}, mc.cores = N_CORES, mc.preschedule = FALSE)
bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) print(res[bad])
res <- res[!bad]
saveRDS(res, "results/estep_raw.rds")
o <- do.call(rbind, lapply(res, `[[`, "orc_sum"))
a <- do.call(rbind, lapply(res, `[[`, "afem"))
b <- do.call(rbind, lapply(res, `[[`, "orc_bin"))
write.csv(aggregate(. ~ case + traj + K + exchange + delta, o[, setdiff(names(o), "rep")], mean,
                    na.action = na.pass), "results/summary_oracle.csv", row.names = FALSE)
write.csv(aggregate(. ~ case + traj + K + exchange + delta, a[, setdiff(names(a), "rep")],
                    function(x) mean(x, na.rm = TRUE), na.action = na.pass),
          "results/summary_afem.csv", row.names = FALSE)
saveRDS(b, "results/oracle_binned.rds")
cat("done\n")
