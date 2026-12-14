##############################################################################
#  AFEM_fast.R  (2026-12-12)
#
#  Vectorised versions of the parts of adaptive_fusion_em() whose cost grows
#  with the number of units n: the E-step, the alpha update, the sufficient
#  statistics of the Theta update, the variance update, the initial fit, the
#  log-likelihood and the final per-unit outputs. The algorithm is unchanged:
#  every function computes the same quantity as its loop version in AFEM.R
#  (up to floating-point summation order). The n-independent parts (fusion
#  weights, ADMM, hard fusion, merge detection, knot refinement) are the
#  original functions.
#
#  adaptive_fusion_em_fast() is the original adaptive_fusion_em() body run
#  with the fast functions in place of the loop ones.
##############################################################################

.mu_het_fast <- function(Theta_k, B, X) {
  n <- dim(X)[1]; m <- dim(X)[2]; p <- dim(X)[3]
  G <- B %*% t(Theta_k)                               # m x p, row t = Theta_k %*% B[t, ]
  mu <- matrix(0, n, m)
  for (j in seq_len(p)) mu <- mu + X[, , j] * rep(G[, j], each = n)
  bad_t <- which(rowSums(!is.finite(G)) > 0)
  if (length(bad_t)) mu[, bad_t] <- NA_real_
  mu                                                   # NA where any X[i,t,] is NA
}

.mu_hom_fast <- function(Z, alpha) {
  if (is.null(Z) || is.null(alpha)) return(NULL)
  n <- dim(Z)[1]; m <- dim(Z)[2]; r <- dim(Z)[3]
  mu <- matrix(0, n, m)
  for (rr in seq_len(r)) mu <- mu + Z[, , rr] * rep(alpha[, rr], each = n)
  mu[is.na(mu)] <- 0                                   # loop version leaves 0 there
  bad_t <- which(rowSums(!is.finite(alpha)) > 0)
  if (length(bad_t)) mu[, bad_t] <- 0
  mu
}

.compute_gamma_fast <- function(Theta, B) {
  K <- length(Theta); m <- nrow(B); p <- nrow(Theta[[1]])
  Gamma <- array(NA_real_, dim = c(K, m, p))
  for (k in seq_len(K)) Gamma[k, , ] <- B %*% t(Theta[[k]])
  Gamma
}

.E_step_fast <- function(Y, X, Z = NULL, alpha = NULL,
                         B, Theta, sigma2, pi_vec, delta = 3L) {
  n <- nrow(Y); m <- ncol(Y); K <- length(Theta)
  pi_mat <- .as_pi_mat(pi_vec, K, m)
  L      <- if (delta > 0) max(0L, as.integer(ceiling(delta)) - 1L) else 0L
  kw_lag <- epan_kernel(-L:L, delta)
  mu_z <- .mu_hom_fast(Z, alpha)
  R    <- if (is.null(mu_z)) Y else Y - mu_z
  logp <- array(NA_real_, dim = c(n, m, K))
  for (k in seq_len(K)) {
    mu_k <- .mu_het_fast(Theta[[k]], B, X)
    ld   <- dnorm(R, mu_k, sqrt(sigma2[k]), log = TRUE)
    ld[is.na(R) | is.na(mu_k)] <- 0                    # skipped terms
    ll <- matrix(0, n, m)
    for (lag in -L:L) {                                # s = t - lag
      kw <- kw_lag[lag + L + 1L]
      if (kw <= 0) next
      tt <- seq_len(m); ss <- tt - lag
      ok <- ss >= 1L & ss <= m
      ll[, tt[ok]] <- ll[, tt[ok]] + kw * ld[, ss[ok], drop = FALSE]
    }
    logp[, , k] <- ll + rep(log(pi_mat[k, ] + 1e-12), each = n)
  }
  mx  <- do.call(pmax, lapply(seq_len(K), function(k) logp[, , k]))
  ex  <- exp(logp - as.vector(mx))
  psi <- ex / as.vector(Reduce(`+`, lapply(seq_len(K), function(k) ex[, , k])))
  psi[rep(is.na(R), K)] <- NA_real_
  psi
}

.update_alpha_fast <- function(Y, Z, psi, Gamma, X, lambda_z = 1e-4,
                               obs_mask = NULL, sigma2 = NULL) {
  if (is.null(Z)) return(NULL)
  n <- dim(Z)[1]; m <- dim(Z)[2]; r <- dim(Z)[3]; K <- dim(psi)[3]
  p <- dim(X)[3]
  if (is.null(obs_mask)) {
    obs_mask <- !is.na(Y)
    for (pp in seq_len(p)) obs_mask <- obs_mask & !is.na(X[, , pp])
    for (rr in seq_len(r)) obs_mask <- obs_mask & !is.na(Z[, , rr])
  }
  if (is.null(sigma2)) sigma2 <- rep(1, K)
  alpha_mat <- matrix(0, m, r)
  for (t in seq_len(m)) {
    Zt <- matrix(Z[, t, ], n, r)
    ok <- obs_mask[, t] & rowSums(is.na(Zt)) == 0
    if (!any(ok)) { alpha_mat[t, ] <- tryCatch(as.numeric(solve(lambda_z * diag(r), numeric(r))), error = function(e) rep(0, r)); next }
    Xt <- matrix(X[ok, t, ], sum(ok), p); Zo <- Zt[ok, , drop = FALSE]
    wsum <- numeric(sum(ok)); vsum <- numeric(sum(ok))
    for (k in seq_len(K)) {
      w <- psi[ok, t, k]; w[is.na(w) | w <= 0] <- 0
      w <- w / sigma2[k]
      res <- Y[ok, t] - as.numeric(Xt %*% Gamma[k, t, ])
      wsum <- wsum + w; vsum <- vsum + w * res
    }
    A_t <- crossprod(Zo, Zo * wsum) + lambda_z * diag(r)
    alpha_mat[t, ] <- tryCatch(as.numeric(solve(A_t, crossprod(Zo, vsum))),
                               error = function(e) rep(0, r))
  }
  alpha_mat
}

# weighted sufficient statistics  sum_{i,t} w_it phi_it phi_it',  sum w phi y,
# phi_it = kronecker(B[t, ], X[i, t, ])
.suff_stats <- function(X, B, Wmat, Yr) {
  m <- dim(X)[2]; p <- dim(X)[3]; q <- ncol(B); d <- p * q
  A <- matrix(0, d, d); b <- numeric(d); wsum <- 0
  for (t in seq_len(m)) {
    w <- Wmat[, t]; ok <- !is.na(w) & w > 0
    if (!any(ok)) next
    Xt <- matrix(X[ok, t, ], sum(ok), p); wt <- w[ok]
    S  <- crossprod(Xt, Xt * wt)
    u  <- as.numeric(crossprod(Xt, wt * Yr[ok, t]))
    bt <- B[t, ]
    A  <- A + kronecker(tcrossprod(bt), S)
    b  <- b + kronecker(bt, u)
    wsum <- wsum + sum(wt)
  }
  list(A = A, b = b, wsum = wsum)
}

.M_step_fusion_fast <- function(Y, X, Z = NULL, B, psi,
                                alpha_cur    = NULL,
                                sigma2_prev  = NULL,
                                Gamma_pilot,
                                time         = NULL,
                                lambda       = 1e-6,
                                lambda_f     = 0.1,
                                lambda_z     = 1e-4,
                                h            = 1.0,
                                delta        = 3L,
                                fuse_thr     = 0.05,
                                gap_thr      = 0.1,
                                w_thr        = 0.5,
                                min_duration = 3L,
                                sigma_min    = 1e-8,
                                rho          = 1.0,
                                max_admm     = 200L,
                                tol_admm     = 1e-4) {
  n <- dim(X)[1]; m <- dim(X)[2]; p <- dim(X)[3]
  q <- ncol(B);   K <- dim(psi)[3]
  if (is.null(time)) time <- seq_len(m)
  if (is.null(sigma2_prev)) sigma2_prev <- rep(1, K)
  obs_mask <- !is.na(Y)
  for (pp in seq_len(p)) obs_mask <- obs_mask & !is.na(X[, , pp])
  if (!is.null(Z))
    for (rr in seq_len(dim(Z)[3])) obs_mask <- obs_mask & !is.na(Z[, , rr])

  alpha_new <- .update_alpha_fast(Y, Z, psi, Gamma_pilot, X, lambda_z = lambda_z,
                                  obs_mask = obs_mask, sigma2 = sigma2_prev)
  mu_z <- .mu_hom_fast(Z, alpha_new)
  W <- compute_fusion_weights(Gamma_pilot, h = h, delta = delta)

  Yr <- if (is.null(mu_z)) Y else Y - mu_z
  Theta  <- vector("list", K)
  Gamma  <- array(NA_real_, dim = c(K, m, p))
  w_sums <- numeric(K)
  for (k in seq_len(K)) {
    Wk <- psi[, , k]; Wk[!obs_mask] <- NA_real_
    ss <- .suff_stats(X, B, Wk, Yr)
    w_sums[k] <- ss$wsum
    theta_vec <- admm_l1_fusion(
      A_k = ss$A / sigma2_prev[k], b_k = ss$b / sigma2_prev[k],
      B = B, p = p, K = K, k = k, Gamma_pilot = Gamma_pilot, W = W,
      lambda = lambda, lambda_f = lambda_f, rho = rho,
      max_iter = max_admm, tol_admm = tol_admm)
    Theta[[k]] <- matrix(theta_vec, nrow = p, ncol = q)
    Gamma[k, , ] <- B %*% t(Theta[[k]])
  }

  pi_cur <- sapply(seq_len(K), function(k) sum(psi[, , k], na.rm = TRUE))
  pi_cur <- pmax(pi_cur / max(sum(pi_cur), 1e-12), 1e-12)
  hf    <- hard_fuse_trajectories(Theta, Gamma, B, pi_cur, fuse_thr)
  Theta <- hf$Theta
  Gamma <- hf$Gamma

  sigma2 <- numeric(K)
  hom <- if (!is.null(mu_z)) mu_z else 0
  for (k in seq_len(K)) {
    w <- psi[, , k]; use <- obs_mask & !is.na(w) & w > 0
    mu_het <- matrix(0, n, m)
    for (j in seq_len(p)) mu_het <- mu_het + X[, , j] * rep(Gamma[k, , j], each = n)
    e2  <- (Y - hom - mu_het)^2
    rss <- sum((w * e2)[use])
    sigma2[k] <- max(rss / max(w_sums[k], 1e-12), sigma_min)
  }

  pi_all <- sapply(seq_len(K), function(k) sum(psi[, , k], na.rm = TRUE))
  pi_all <- pmax(pi_all / max(sum(obs_mask), 1), 1e-12); pi_all <- pi_all / sum(pi_all)
  pi_vec <- matrix(NA_real_, K, m)
  for (t in seq_len(m)) {
    ot <- obs_mask[, t]
    if (!any(ot)) { pi_vec[, t] <- pi_all; next }
    pk <- vapply(seq_len(K), function(k) mean(psi[ot, t, k], na.rm = TRUE), 0)
    pk[!is.finite(pk)] <- 0
    pk <- pmax(pk, 1e-12)
    pi_vec[, t] <- pk / sum(pk)
  }

  merge_info <- detect_merge_regions(Gamma = Gamma, W = W, time = time,
                                     gap_thr = gap_thr, w_thr = w_thr,
                                     min_duration = min_duration)
  list(Theta = Theta, Gamma = Gamma, alpha = alpha_new, sigma2 = sigma2,
       pi = pi_vec, merge_info = merge_info, fused_pairs = hf$fused_pairs)
}

.init_params_fast <- function(Y, X, Z = NULL, B, K) {
  n <- nrow(Y); m <- ncol(Y); p <- dim(X)[3]; q <- ncol(B)
  early_cols  <- max(1L, min(m, as.integer(ceiling(m * 0.2))))
  y_start     <- rowMeans(Y[, seq_len(early_cols), drop = FALSE], na.rm = TRUE)
  y_start[!is.finite(y_start)] <- NA
  cuts        <- quantile(y_start, probs = seq(0, 1, length.out = K + 1), na.rm = TRUE)
  if (anyDuplicated(cuts) == 0L) {
    grp_init <- as.integer(cut(y_start, breaks = cuts, include.lowest = TRUE))
  } else {
    n_ok     <- sum(!is.na(y_start))
    rk       <- rank(y_start, ties.method = "first", na.last = "keep")
    grp_init <- as.integer(pmin(K, ceiling(K * rk / max(n_ok, 1L))))
  }
  grp_init[is.na(grp_init)] <- 1L
  okc <- !is.na(Y); for (j in seq_len(p)) okc <- okc & !is.na(X[, , j])
  Theta <- vector("list", K)
  for (k in seq_len(K)) {
    idx_k <- which(grp_init == k)
    if (length(idx_k) < 3) idx_k <- seq_len(n)
    Wk <- matrix(NA_real_, n, m); Wk[idx_k, ] <- 1; Wk[!okc] <- NA_real_
    if (sum(!is.na(Wk)) < 2) { Theta[[k]] <- matrix(0, p, q); next }
    ss   <- .suff_stats(X, B, Wk, Y)
    coef <- tryCatch(solve(ss$A + 1e-2 * diag(p * q), ss$b),
                     error = function(e) rep(0, p * q))
    Theta[[k]] <- matrix(coef, p, q)
  }
  alpha_init <- if (!is.null(Z)) matrix(0, m, dim(Z)[3]) else NULL
  list(Theta = Theta, alpha = alpha_init,
       sigma2 = rep(max(var(as.vector(Y), na.rm = TRUE) / K, 1e-4), K),
       pi_vec = rep(1 / K, K))
}

.compute_loglik_fast <- function(Y, X, Z = NULL, alpha = NULL,
                                 B, Theta, sigma2, pi_vec) {
  n <- nrow(Y); m <- ncol(Y); K <- length(Theta)
  pi_mat <- .as_pi_mat(pi_vec, K, m)
  mu_z   <- .mu_hom_fast(Z, alpha)
  hom    <- if (is.null(mu_z)) 0 else mu_z
  lp <- array(NA_real_, dim = c(n, m, K)); mu1 <- NULL
  for (k in seq_len(K)) {
    mu_k <- .mu_het_fast(Theta[[k]], B, X)
    if (k == 1L) mu1 <- mu_k
    lp[, , k] <- rep(log(pi_mat[k, ] + 1e-12), each = n) +
      dnorm(Y, hom + mu_k, sqrt(sigma2[k]), log = TRUE)
  }
  use <- !is.na(Y) & !is.na(mu1)
  mx  <- do.call(pmax, lapply(seq_len(K), function(k) lp[, , k]))
  ex  <- exp(lp - as.vector(mx))
  tot <- mx + log(Reduce(`+`, lapply(seq_len(K), function(k) ex[, , k])))
  sum(tot[use])
}

#' adaptive_fusion_em_fast
#'
#' Same algorithm and arguments as \code{adaptive_fusion_em()}, with the
#' n-dependent loops vectorised (see \code{R/AFEM_fast.R}).
#'
#' @param ... Arguments of \code{adaptive_fusion_em()}.
#' @export
adaptive_fusion_em_fast <- local({
  f   <- NULL
  function(...) {
    if (is.null(f)) {
      f <<- adaptive_fusion_em
      env <- new.env(parent = environment(adaptive_fusion_em))
      env$E_step         <- .E_step_fast
      env$M_step_fusion  <- .M_step_fusion_fast
      env$init_params    <- .init_params_fast
      env$compute_loglik <- .compute_loglik_fast
      env$compute_gamma  <- .compute_gamma_fast
      environment(f) <<- env
    }
    f(...)
  }
})
