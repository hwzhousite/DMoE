##############################################################################
#  fin_metrics.R — self-contained metrics for the F1–F4 scenarios
#
#  Truth comes from the design (dat$eff_class, dat$K_eff, dat$events), not from
#  a 5%-of-range tolerance on ||gamma_k(t)||, so a crossing never counts as a
#  merge and two different vectors of equal norm are never aliased.
#
#  fin_adapt_fit()      unify fit output: Gamma (K x m x p), labels (n x m), beta
#  fin_metrics()        one row of metrics for a fitted method
#     beta_RMSE, beta_cover    unit-level coefficients (paper eq. beta-rmse)
#     gamma_RMSE, gamma_sup    group trajectories, best of K! permutations
#     alpha_RMSE               homogeneous coefficients (if returned)
#     ARI_raw                  mean_t ARI(estimated labels, effective truth)
#     ARI_eff                  same, after fusing estimated groups whose
#                              trajectories are closer than thr at t
#     K_acc, K_MAE             K_hat(t) vs K_eff(t)
#     ev_detect, ev_err        share of true merge/branch events detected
#                              (same direction, within +-ev_win) and mean |dt|
#     switch_rate              spurious label switches per unit-period where
#                              the truth did not switch (crossing diagnostic)
##############################################################################

.fin_perms <- function(K) {
  if (K == 1L) return(list(1L))
  out <- list()
  for (i in seq_len(K)) for (s in .fin_perms(K - 1L))
    out[[length(out) + 1L]] <- c(i, setdiff(seq_len(K), i)[s])
  out
}

.fin_ari <- function(a, b) {
  ok <- !(is.na(a) | is.na(b)); a <- a[ok]; b <- b[ok]
  n <- length(a); if (n < 2L) return(NA_real_)
  tab <- table(a, b); ch2 <- function(x) x * (x - 1) / 2
  sij <- sum(ch2(tab)); sa <- sum(ch2(rowSums(tab))); sb <- sum(ch2(colSums(tab)))
  e <- sa * sb / ch2(n); mx <- (sa + sb) / 2
  if (abs(mx - e) < 1e-12) return(1)
  (sij - e) / (mx - e)
}

# Union-find components of {k : d(k, l) < thr} at one time point.
.fin_components <- function(Gt, thr) {                 # Gt: K x p
  K <- nrow(Gt); par <- seq_len(K)
  root <- function(x) { while (par[x] != x) x <- par[x]; x }
  if (K > 1L) for (a in 1:(K - 1L)) for (b in (a + 1L):K)
    if (all(is.finite(Gt[a, ])) && all(is.finite(Gt[b, ])) &&
        sqrt(sum((Gt[a, ] - Gt[b, ])^2)) < thr) {
      ra <- root(a); rb <- root(b); if (ra != rb) par[rb] <- ra
    }
  r <- vapply(seq_len(K), root, 1L); match(r, unique(r))
}

# Threshold for "same centre": thr_rel x median_t of the largest true pairwise
# distance.  Identical for every method in a data set.
fin_threshold <- function(dat, thr_rel = 0.15) {
  G <- dat$G; K <- dim(G)[1]
  if (K < 2L) return(Inf)
  dmax <- vapply(seq_len(dim(G)[2]), function(tt) max(dist(G[, tt, ])), 0)
  thr_rel * median(dmax)
}

fin_adapt_fit <- function(fit, dat, method) {
  n <- nrow(dat$Y); m <- ncol(dat$Y); p <- dim(dat$G)[3]
  Gam <- if (!is.null(fit$Gamma) && length(dim(fit$Gamma)) == 3L) fit$Gamma else fit$Gamma_hat
  sg  <- as.integer(fit$subject_group)
  gm  <- fit$group_matrix
  if (is.null(gm) || !all(dim(gm) == c(n, m))) gm <- matrix(sg, n, m)
  gm <- matrix(as.integer(gm), n, m)
  for (i in seq_len(n)) {                      # fill unobserved periods
    miss <- is.na(gm[i, ])
    if (any(miss)) gm[i, miss] <- if (length(sg) >= i && !is.na(sg[i])) sg[i] else 1L
  }
  bha <- fit$beta_hat_arr
  if (method %in% c("AFEM", "HMM-Reg", "GFE-break") || is.null(bha)) {
    if (!is.null(Gam)) {                       # time-varying assignment
      Kf <- dim(Gam)[1]
      bha <- array(NA_real_, c(n, m, dim(Gam)[3]))
      for (tt in seq_len(m)) {
        g <- pmin(pmax(gm[, tt], 1L), Kf)
        bha[, tt, ] <- Gam[g, tt, , drop = FALSE]
      }
    }
  }
  list(Gamma = Gam, labels = gm, beta = bha, alpha = fit$alpha)
}

fin_metrics <- function(fit, dat, method, thr_rel = 0.15, ev_win = 0.10) {
  a <- fin_adapt_fit(fit, dat, method)
  n <- nrow(dat$Y); m <- ncol(dat$Y); K <- dim(dat$G)[1]; p <- dim(dat$G)[3]
  out <- list(beta_RMSE = NA, beta_cover = NA, gamma_RMSE = NA, gamma_sup = NA,
              alpha_RMSE = NA, ARI_raw = NA, ARI_eff = NA, K_acc = NA, K_MAE = NA,
              ev_detect = NA, ev_err = NA, switch_rate = NA)
  # --- coefficients
  if (!is.null(a$beta)) {
    pp <- min(p, dim(a$beta)[3])
    d  <- a$beta[, , seq_len(pp), drop = FALSE] - dat$beta_true[, , seq_len(pp), drop = FALSE]
    out$beta_RMSE  <- sqrt(mean(d^2, na.rm = TRUE))
    out$beta_cover <- mean(!is.na(d))
  }
  Gam <- a$Gamma
  if (!is.null(Gam) && !anyNA(Gam)) {
    Kf <- dim(Gam)[1]; pp <- min(p, dim(Gam)[3])
    if (Kf < K) Gam <- Gam[c(seq_len(Kf), rep(Kf, K - Kf)), , , drop = FALSE]
    Gam <- Gam[seq_len(K), , seq_len(pp), drop = FALSE]
    best <- Inf; bp <- seq_len(K)
    for (pr in .fin_perms(K)) {
      v <- mean((Gam[pr, , , drop = FALSE] - dat$G[, , seq_len(pp), drop = FALSE])^2)
      if (v < best) { best <- v; bp <- pr }
    }
    out$gamma_RMSE <- sqrt(best)
    out$gamma_sup  <- max(sqrt(apply((Gam[bp, , , drop = FALSE] -
                                      dat$G[, , seq_len(pp), drop = FALSE])^2, c(1, 2), sum)))
  }
  if (!is.null(a$alpha) && !is.null(dat$alpha_true) &&
      all(dim(as.matrix(a$alpha)) == dim(dat$alpha_true)))
    out$alpha_RMSE <- sqrt(mean((a$alpha - dat$alpha_true)^2, na.rm = TRUE))
  # --- partitions and K(t)
  thr <- fin_threshold(dat, thr_rel)
  truth_lab <- function(tt) dat$eff_class[cbind(dat$true_groups[, tt], tt)]
  ari_r <- ari_e <- rep(NA_real_, m); K_hat <- rep(NA_integer_, m)
  for (tt in seq_len(m)) {
    tl <- truth_lab(tt); el <- a$labels[, tt]
    ari_r[tt] <- .fin_ari(el, tl)
    if (!is.null(Gam) && !anyNA(Gam)) {
      Kf <- dim(a$Gamma)[1]
      comp <- .fin_components(matrix(a$Gamma[, tt, ], nrow = Kf), thr)
      K_hat[tt] <- max(comp)
      ari_e[tt] <- .fin_ari(comp[pmin(pmax(el, 1L), Kf)], tl)
    }
  }
  out$ARI_raw <- mean(ari_r, na.rm = TRUE)
  if (!all(is.na(ari_e))) out$ARI_eff <- mean(ari_e, na.rm = TRUE)
  if (!anyNA(K_hat)) {
    out$K_acc <- mean(K_hat == dat$K_eff); out$K_MAE <- mean(abs(K_hat - dat$K_eff))
    ev <- dat$events
    if (nrow(ev)) {
      kh <- K_hat                                    # debounce: drop runs shorter than 3
      r <- rle(kh); short <- which(r$lengths < 3L & seq_along(r$lengths) > 1L)
      for (s in short) r$values[s] <- r$values[s - 1L]
      kh <- inverse.rle(r)
      d <- diff(kh); est_idx <- which(d != 0) + 1L
      est_type <- ifelse(d[est_idx - 1L] < 0, "merge", "branch")
      hit <- err <- rep(NA_real_, nrow(ev))
      for (e in seq_len(nrow(ev))) {
        cand <- est_idx[est_type == ev$type[e]]
        dt <- abs(dat$t_seq[cand] - ev$t[e])
        hit[e] <- any(dt <= ev_win)
        if (hit[e]) err[e] <- min(dt)
      }
      out$ev_detect <- mean(hit); out$ev_err <- if (any(hit)) mean(err, na.rm = TRUE) else NA
    }
  }
  # --- spurious switching (truth unchanged, both periods distinct-K regime)
  tg <- dat$true_groups
  same <- tg[, -1, drop = FALSE] == tg[, -m, drop = FALSE]
  full <- matrix(dat$K_eff[-1] == K & dat$K_eff[-m] == K, n, m - 1L, byrow = TRUE)
  sw <- a$labels[, -1, drop = FALSE] != a$labels[, -m, drop = FALSE]
  if (any(same & full)) out$switch_rate <- mean(sw[same & full])
  out
}

# Oracle of paper eq. (oracle): true effective partition and true alpha known;
# per-t OLS of Y - z'alpha on x within each effective class.
fit_fin_oracle <- function(dat) {
  n <- nrow(dat$Y); m <- ncol(dat$Y); p <- dim(dat$X)[3]; K <- dim(dat$G)[1]
  R <- dat$Y
  if (!is.null(dat$Z)) for (j in seq_len(dim(dat$Z)[3]))
    R <- R - dat$Z[, , j] * matrix(dat$alpha_true[, j], n, m, byrow = TRUE)
  Gam <- array(NA_real_, c(K, m, p)); bha <- array(NA_real_, c(n, m, p))
  for (tt in seq_len(m)) {
    cl <- dat$eff_class[cbind(dat$true_groups[, tt], tt)]
    for (c in unique(cl)) {
      ii <- which(cl == c & !is.na(R[, tt]))
      if (length(ii) <= p) next
      Xc <- matrix(dat$X[ii, tt, ], ncol = p)
      b  <- solve(crossprod(Xc) + 1e-8 * diag(p), crossprod(Xc, R[ii, tt]))
      bha[cl == c, tt, ] <- matrix(b, sum(cl == c), p, byrow = TRUE)
      for (k in which(dat$eff_class[, tt] == c)) Gam[k, tt, ] <- b
    }
  }
  list(subject_group = dat$true_groups[, 1], group_matrix = dat$true_groups,
       Gamma = Gam, beta_hat_arr = bha, alpha = dat$alpha_true)
}
