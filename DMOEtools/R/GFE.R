##############################################################################
#  GFE.R — two literature baselines that the simulation study was missing
#
#  1. fit_gfe_tv()    Grouped fixed-effects / grouped-patterns estimator with
#                     smooth time-varying group slopes (Bonhomme & Manresa 2015,
#                     Econometrica; spline version in the spirit of Su, Wang &
#                     Jin 2019, JBES).  Static memberships, K given.
#                     Alternates (a) per-group B-spline ridge for Theta_k,
#                     (b) shared alpha_t for Z (homogeneous, per-t pooled OLS),
#                     (c) reassignment of each unit to the group with the
#                     smallest residual sum of squares over its observed times.
#  2. fit_gfe_break() Panel group structure with ONE structural break in the
#                     memberships and coefficients (Lumsdaine, Okui & Wang
#                     2023, J. Econometrics).  The break date is chosen on a
#                     grid by total SSR; GFE is run separately before / after;
#                     post-break labels are matched to pre-break labels by the
#                     Hungarian algorithm on coefficient distance at the break.
#
#  Interface and output follow the other baselines:
#    fit(Y, X, Z, K, ...) -> list(subject_group, group_matrix, Gamma_hat,
#                                 Gamma, gamma_hat, beta_hat_arr, alpha, time_sec)
#  Needs: splines, clue (Hungarian).
##############################################################################

# [pkg] removed top-level: library(splines)  (now in DESCRIPTION Imports)

.gfe_core <- function(Y, X, Z, K, cols, df = 8L, lambda = 1e-3,
                      n_start = 10L, max_iter = 50L, seed = 1L) {
  n <- nrow(Y); m_all <- ncol(Y); p <- dim(X)[3]
  r <- if (is.null(Z)) 0L else dim(Z)[3]
  m <- length(cols)
  tt <- seq(0, 1, length.out = m_all)[cols]
  df <- min(df, max(4L, m - 1L))
  B <- bs(tt, df = df, intercept = TRUE); q <- ncol(B)
  Yc <- Y[, cols, drop = FALSE]
  Xc <- X[, cols, , drop = FALSE]
  Zc <- if (r) Z[, cols, , drop = FALSE] else NULL
  obs <- !is.na(Yc) & apply(!is.na(Xc), c(1, 2), all)
  if (r) obs <- obs & apply(!is.na(Zc), c(1, 2), all)
  # design rows phi_it = x_it (x) b_t  (same layout as .phi in utils_baseline)
  idx <- which(obs, arr.ind = TRUE)                       # (i, t) pairs
  Phi <- t(vapply(seq_len(nrow(idx)), function(a)
    as.numeric(outer(Xc[idx[a, 1], idx[a, 2], ], B[idx[a, 2], ])), numeric(p * q)))
  yv  <- Yc[idx]
  zoff <- function(alpha) if (!r) 0 else
    vapply(seq_len(nrow(idx)), function(a) sum(Zc[idx[a, 1], idx[a, 2], ] * alpha[idx[a, 2], ]), 0)
  fit_theta <- function(g, alpha) {
    yr <- yv - zoff(alpha); gi <- g[idx[, 1]]
    lapply(seq_len(K), function(k) {
      s <- gi == k
      if (sum(s) < p * q / 2) return(matrix(0, p, q))
      A <- Phi[s, , drop = FALSE]
      matrix(solve(crossprod(A) + lambda * diag(p * q), crossprod(A, yr[s])), p, q)
    })
  }
  pred_k <- function(Th) sapply(Th, function(T_) as.numeric(Phi %*% as.numeric(T_)))
  fit_alpha <- function(g, Th) {
    if (!r) return(NULL)
    P <- pred_k(Th); res <- yv - P[cbind(seq_along(yv), g[idx[, 1]])]
    al <- matrix(0, m, r)
    for (s in seq_len(m)) {
      w <- which(idx[, 2] == s); if (length(w) <= r) next
      Zs <- t(vapply(w, function(a) Zc[idx[a, 1], s, ], numeric(r)))
      if (r == 1L) Zs <- matrix(Zs, ncol = 1)
      al[s, ] <- solve(crossprod(Zs) + 1e-6 * diag(r), crossprod(Zs, res[w]))
    }
    al
  }
  assign_g <- function(Th, alpha) {
    P <- pred_k(Th); e2 <- (yv - zoff(alpha) - P)^2
    ssr <- apply(e2, 2L, function(col) tapply(col, factor(idx[, 1], levels = seq_len(n)), sum))
    ssr[is.na(ssr)] <- 0
    list(g = max.col(-ssr, ties.method = "first"), obj = sum(apply(ssr, 1L, min)))
  }
  best <- NULL
  set.seed(seed)
  for (st in seq_len(n_start)) {
    g <- sample.int(K, n, replace = TRUE)
    alpha <- if (r) matrix(0, m, r) else NULL
    obj_old <- Inf
    for (it in seq_len(max_iter)) {
      Th <- fit_theta(g, alpha)
      alpha <- fit_alpha(g, Th)
      a <- assign_g(Th, alpha)
      if (all(a$g == g) || abs(obj_old - a$obj) < 1e-8 * abs(a$obj)) { g <- a$g; obj <- a$obj; break }
      g <- a$g; obj_old <- obj <- a$obj
    }
    if (is.null(best) || obj < best$obj) best <- list(g = g, Th = Th, alpha = alpha, obj = obj)
  }
  Gam <- array(NA_real_, c(K, m, p))
  for (k in seq_len(K)) Gam[k, , ] <- t(best$Th[[k]] %*% t(B))
  list(g = best$g, Gamma = Gam, alpha = best$alpha, obj = best$obj, cols = cols)
}

.gfe_pack <- function(g_mat, Gam, alpha, t0) {
  n <- nrow(g_mat); m <- ncol(g_mat); K <- dim(Gam)[1]; p <- dim(Gam)[3]
  bha <- array(NA_real_, c(n, m, p))
  for (tt in seq_len(m)) bha[, tt, ] <- Gam[g_mat[, tt], tt, , drop = FALSE]
  sg <- apply(g_mat, 1L, function(g) as.integer(names(which.max(table(g)))))
  gh <- apply(Gam, c(1, 2), function(v) if (length(v) == 1L) v else sqrt(sum(v^2)))
  list(subject_group = sg, group_matrix = g_mat, Gamma_hat = Gam, Gamma = Gam,
       gamma_hat = gh, beta_hat_arr = bha, alpha = alpha,
       time_sec = proc.time()[["elapsed"]] - t0)
}

#' fit_gfe_tv
#'
#' See the comments above this function in the source file
#' (\code{R/GFE.R}) for the algorithm description.
#'
#' @param Y See source (default in usage).
#' @param X See source (default in usage).
#' @param Z See source (default in usage).
#' @param K See source (default in usage).
#' @param df See source (default in usage).
#' @param lambda See source (default in usage).
#' @param n_start See source (default in usage).
#' @param max_iter See source (default in usage).
#' @param seed See source (default in usage).
#' @export
fit_gfe_tv <- function(Y, X, Z = NULL, K = 2L, df = 8L, lambda = 1e-3,
                       n_start = 10L, max_iter = 50L, seed = 1L) {
  t0 <- proc.time()[["elapsed"]]
  m <- ncol(Y)
  f <- .gfe_core(Y, X, Z, K, seq_len(m), df, lambda, n_start, max_iter, seed)
  out <- .gfe_pack(matrix(f$g, nrow(Y), m), f$Gamma, f$alpha, t0)
  out$objective <- f$obj
  out
}

#' fit_gfe_break
#'
#' See the comments above this function in the source file
#' (\code{R/GFE.R}) for the algorithm description.
#'
#' @param Y See source (default in usage).
#' @param X See source (default in usage).
#' @param Z See source (default in usage).
#' @param K See source (default in usage).
#' @param df See source (default in usage).
#' @param lambda See source (default in usage).
#' @param break_grid See source (default in usage).
#' @param n_start See source (default in usage).
#' @param max_iter See source (default in usage).
#' @param seed See source (default in usage).
#' @export
fit_gfe_break <- function(Y, X, Z = NULL, K = 2L, df = 6L, lambda = 1e-3,
                          break_grid = seq(0.2, 0.8, by = 0.05),
                          n_start = 5L, max_iter = 30L, seed = 1L) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(Y); m <- ncol(Y); p <- dim(X)[3]
  r <- if (is.null(Z)) 0L else dim(Z)[3]
  cand <- unique(pmin(pmax(round(break_grid * m), 6L), m - 6L))
  best <- NULL
  for (b in cand) {
    f1 <- .gfe_core(Y, X, Z, K, seq_len(b), df, lambda, n_start, max_iter, seed)
    f2 <- .gfe_core(Y, X, Z, K, (b + 1L):m, df, lambda, n_start, max_iter, seed)
    if (is.null(best) || f1$obj + f2$obj < best$obj)
      best <- list(b = b, f1 = f1, f2 = f2, obj = f1$obj + f2$obj)
  }
  f1 <- best$f1; f2 <- best$f2; b <- best$b
  # match post-break groups to pre-break groups at the break (Hungarian)
  D <- outer(seq_len(K), seq_len(K), Vectorize(function(a, c)
    sum((f1$Gamma[a, b, ] - f2$Gamma[c, 1, ])^2)))
  perm <- as.integer(clue::solve_LSAP(D))          # pre a  <->  post perm[a]
  inv  <- order(perm)                               # post c -> pre inv[c]
  Gam <- array(NA_real_, c(K, m, p))
  Gam[, seq_len(b), ] <- f1$Gamma
  Gam[, (b + 1L):m, ] <- f2$Gamma[perm, , , drop = FALSE]
  g_mat <- cbind(matrix(f1$g, n, b), matrix(inv[f2$g], n, m - b))
  alpha <- if (r) rbind(f1$alpha, f2$alpha) else NULL
  out <- .gfe_pack(g_mat, Gam, alpha, t0)
  out$break_idx <- b; out$break_t <- (b - 1) / (m - 1); out$objective <- best$obj
  out
}
