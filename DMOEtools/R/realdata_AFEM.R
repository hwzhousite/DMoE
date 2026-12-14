##############################################################################
#  AFEM.R  (auto-converted from src/realdata/AFEM.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Real-data estimator for the CRSP backtest. **New** (no NIPS2026 counterpart):
# it wraps `adaptive_fusion_em()` from `../AFEM.Rmd` (the fixed
# `weekly/2026July5` version) in the `f(Y_hist, X_hist, t_end, ...) -> list(beta)`
# interface used by `backtest()`. Load with `load_realdata_methods("AFEM")`, which
# also loads `../AFEM.Rmd`.

# ==== Design choices ========================================================

# - **Design matrix.** AFEM's model is `Y_it = x_it' Theta_k b(t) + e`. The
#   intercept is added as an extra covariate (`cbind(1, X)`), so every group has
#   its own time-varying intercept and slopes; `Z = NULL`.
# - **Fitting sample.** A window has up to a few thousand firms and AFEM's
#   E- and M-steps are R loops over firms and months. AFEM is therefore fitted on
#   at most `N_FIT` firms (default 300) that have at least `MIN_OBS` complete
#   months in the window, drawn with a fixed seed per refit.
# - **Scale.** `Y` is divided by its window standard deviation before
#   fitting and the coefficients are scaled back, so AFEM's absolute
#   thresholds (`fuse_thr`, `gap_thr`) are in noise units rather than raw
#   return units (raw monthly returns would fuse every pair of groups).
# - **Cost.** One EM iteration on 150 firms x 120 months x 16 covariates took
#   about 7 s, roughly linear in firms. With the defaults (300 firms,
#   `max_iter = 15`) a refit is a few minutes, and the full CRSP backtest with
#   `REFIT_EVERY = 12` takes a few hours.
# - **Group coefficients.** For group k the forecast coefficient is the mean of
#   `Gamma[k, w, ]` over the last `K_AVG` window months (as in the other
#   estimators).
# - **Firm assignment.** Every firm, fitted or not, is assigned to the group
#   whose `Gamma[k, w, ]` gives the smallest mean squared residual over its last
#   `ASSIGN_WIN` observed months, so firms outside the fitting sample also get a
#   group.
# - **Refitting.** Fitting AFEM every month is slow, so it is refitted every
#   `REFIT_EVERY` months (default 12). In between, the last fit's group
#   trajectories are kept and only the firm assignment is recomputed on the
#   current window. Set `REFIT_EVERY = 1` to refit every month.

# ==== est_afem ==============================================================

.afem_cache <- new.env(parent = emptyenv())

#' est_afem
#'
#' See the comments above this function in the source file
#' (\code{R/realdata_AFEM.R}) for the algorithm description.
#'
#' @param Y_hist See source (default in usage).
#' @param X_hist See source (default in usage).
#' @param t_end See source (default in usage).
#' @param K See source (default in usage).
#' @param N_FIT See source (default in usage).
#' @param MIN_OBS See source (default in usage).
#' @param K_AVG See source (default in usage).
#' @param ASSIGN_WIN See source (default in usage).
#' @param REFIT_EVERY See source (default in usage).
#' @param AFEM_ARGS See source (default in usage).
#' @param seed See source (default in usage).
#' @param save_dir See source (default in usage).
#' @param save_tag See source (default in usage).
#' @param ... Further arguments (see source).
#' @export
est_afem <- function(Y_hist, X_hist, t_end,
                     K           = 3L,
                     N_FIT       = 300L,
                     MIN_OBS     = 60L,
                     K_AVG       = 12L,
                     ASSIGN_WIN  = 12L,
                     REFIT_EVERY = 12L,
                     AFEM_ARGS   = list(df_init = 8L, lambda = 1e-4,
                                        lambda_f = 0.3, lambda_z = 1e-4,
                                        h = 1.0, delta_w = 3L, fuse_thr = 0.1,
                                        min_duration = 6L, rho = 1.0,
                                        max_admm = 100L, tol_admm = 1e-4,
                                        max_iter = 15L, tol = 1e-4),
                     seed        = 2026L,
                     save_dir    = NULL,
                     save_tag    = "afem",
                     ...) {
  if (!exists("adaptive_fusion_em", mode = "function"))
    stop("est_afem: adaptive_fusion_em() not loaded (load_realdata_methods('AFEM'))")

  n_firms <- nrow(Y_hist); W <- ncol(Y_hist); p <- dim(X_hist)[3]
  Xb <- array(1, dim = c(n_firms, W, p + 1L))          # intercept + p slopes
  Xb[, , -1L] <- X_hist
  obs <- !is.na(Y_hist)
  for (j in seq_len(p)) obs <- obs & !is.na(X_hist[, , j])

  ## ── Step 1: (re)fit AFEM on a sample of firms, or reuse the last fit ──────
  key   <- paste(save_tag, K, N_FIT, MIN_OBS, W, p, sep = "|")
  prev  <- .afem_cache[[key]]
  refit <- is.null(prev) || REFIT_EVERY <= 1L || t_end < prev$t_fit ||
           (t_end - prev$t_fit) >= REFIT_EVERY
  if (refit) {
    elig <- which(rowSums(obs) >= MIN_OBS)
    if (length(elig) < K * (p + 2L)) return(NULL)
    set.seed(seed + t_end)
    fit_idx <- if (length(elig) > N_FIT) sort(sample(elig, N_FIT)) else elig
    Yf <- Y_hist[fit_idx, , drop = FALSE]
    Xf <- Xb[fit_idx, , , drop = FALSE]
    Yf[!obs[fit_idx, ]] <- NA
    # Returns are ~0.1 in scale, so AFEM's absolute thresholds (fuse_thr,
    # gap_thr) would fuse every pair of groups. Fit on Y / sd(Y) and scale
    # the coefficients back.
    y_scale <- stats::sd(Yf, na.rm = TRUE)
    if (!is.finite(y_scale) || y_scale <= 0) y_scale <- 1
    fit <- do.call(adaptive_fusion_em,
                   c(list(Y = Yf / y_scale, X = Xf, Z = NULL, K = K,
                          verbose = FALSE),
                     AFEM_ARGS))
    G <- fit$Gamma * y_scale                             # K x W x (p+1)
    if (is.null(G) || anyNA(G[, W, ])) return(NULL)
    w_avg  <- seq(max(1L, W - K_AVG + 1L), W)
    beta_k <- t(vapply(seq_len(K), function(k)
      colMeans(G[k, w_avg, , drop = FALSE][1L, , , drop = TRUE]),
      numeric(p + 1L)))                                  # K x (p+1)
    prev <- list(t_fit = t_end, Gamma = G, beta_k = beta_k,
                 fit_idx = fit_idx, n_iter = fit$n_iter,
                 merge_info = fit$merge_info)
    .afem_cache[[key]] <- prev
  }
  G <- prev$Gamma; beta_k <- prev$beta_k
  # A reused fit is shifted by (t_end - t_fit) months; align window month w
  # with the fit's month w + shift (months past the old window use its end).
  shift <- t_end - prev$t_fit
  w_map <- pmin(seq_len(W) + shift, W)

  ## ── Step 2: assign every firm by recent residuals ────────────────────────
  w_asg <- seq(max(1L, W - ASSIGN_WIN + 1L), W)
  sse <- matrix(0, n_firms, K); cnt <- integer(n_firms)
  for (w in w_asg) {
    ok <- obs[, w]
    if (!any(ok)) next
    Xw <- Xb[ok, w, , drop = FALSE][, 1L, , drop = TRUE]
    if (!is.matrix(Xw)) Xw <- matrix(Xw, nrow = sum(ok))
    for (k in seq_len(K))
      sse[ok, k] <- sse[ok, k] + (Y_hist[ok, w] - Xw %*% G[k, w_map[w], ])^2
    cnt[ok] <- cnt[ok] + 1L
  }
  cls <- rep(NA_integer_, n_firms)
  has <- cnt > 0L
  cls[has] <- max.col(-sse[has, , drop = FALSE], ties.method = "first")

  beta_out <- matrix(NA_real_, n_firms, p + 1L)
  beta_out[has, ] <- beta_k[cls[has], , drop = FALSE]

  result <- list(beta = beta_out, seg = cls, beta_k = beta_k,
                 refit = refit, t_fit = prev$t_fit, n_fit = length(prev$fit_idx),
                 K = K, t_end = t_end, strategy = save_tag)
  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}


# ==== est_afem2 (2026-12-11) ================================================
# Corrected real-data wrapper. Two problems with est_afem() above:
#  1. The CRSP characteristics in crsp_origin.rds are on their raw scales
#     (e.g. sd(ACC) ~ 1000, sd(ATO) ~ 0.003), but AFEM's ridge, L1-fusion and
#     hard-fusion thresholds are absolute, so the slope trajectories were
#     distorted. est_afem2 fits AFEM on z-scored characteristics (mean / sd over
#     the window, all firms; causal) and maps the coefficients back to the raw
#     scale exactly: b_raw = b_std / s, intercept -= sum(b_std * mu / s).
#  2. With the intercept inside X every group had its own intercept, so groups
#     separated mainly by return level (13% per month apart on average) and
#     firms were then ranked by their recent returns. With
#     COMMON_INTERCEPT = TRUE the intercept is AFEM's homogeneous part
#     (Z = 1, alpha_t common to all firms, as z_t' alpha_t in the paper's model)
#     and groups differ only in their characteristic slopes.
# Firm assignment: as in est_afem, smallest squared residual over the last
# ASSIGN_WIN months, but residuals are taken after removing each month's
# cross-sectional mean, so a common month effect cannot drive the assignment.

#' est_afem2
#'
#' Corrected AFEM real-data estimator; see the comments above this function in
#' \code{R/realdata_AFEM.R}.
#'
#' @param Y_hist,X_hist,t_end See \code{est_afem}.
#' @param K,N_FIT,MIN_OBS,K_AVG,ASSIGN_WIN,REFIT_EVERY,AFEM_ARGS,seed,save_dir,save_tag See \code{est_afem}.
#' @param COMMON_INTERCEPT logical: intercept as the homogeneous part (TRUE) or a group-specific slope (FALSE).
#' @param STANDARDIZE logical: z-score the characteristics before fitting.
#' @param FAST logical: use DMOE::adaptive_fusion_em_fast() (same algorithm, vectorised).
#' @param FIT_CACHE_DIR NULL, or a folder where each refit is saved as fit_tXXXX.rds and read back if present.
#' @param ... Ignored.
#' @export
est_afem2 <- function(Y_hist, X_hist, t_end,
                      K           = 3L,
                      N_FIT       = 300L,
                      MIN_OBS     = 60L,
                      K_AVG       = 12L,
                      ASSIGN_WIN  = 12L,
                      REFIT_EVERY = 12L,
                      COMMON_INTERCEPT = TRUE,
                      STANDARDIZE = TRUE,
                      AFEM_ARGS   = list(df_init = 8L, lambda = 1e-4,
                                         lambda_f = 0.3, lambda_z = 1e-4,
                                         h = 1.0, delta_w = 3L, fuse_thr = 0.1,
                                         min_duration = 6L, rho = 1.0,
                                         max_admm = 100L, tol_admm = 1e-4,
                                         max_iter = 15L, tol = 1e-4),
                      seed        = 2026L,
                      save_dir    = NULL,
                      save_tag    = "afem2",
                      FIT_CACHE_DIR = NULL,
                      FAST        = FALSE,
                      ...) {
  n_firms <- nrow(Y_hist); W <- ncol(Y_hist); p <- dim(X_hist)[3]
  obs <- !is.na(Y_hist)
  for (j in seq_len(p)) obs <- obs & !is.na(X_hist[, , j])

  ## standardisation constants from the window (all firms, observed cells)
  mu <- rep(0, p); s <- rep(1, p)
  if (STANDARDIZE) for (j in seq_len(p)) {
    v <- X_hist[, , j][obs]
    mu[j] <- mean(v); s[j] <- stats::sd(v)
    if (!is.finite(s[j]) || s[j] <= 0) s[j] <- 1
  }
  # standardise only the slices that are used (fit sample, assignment months),
  # to keep memory low
  std <- function(A) { for (j in seq_len(p)) A[, , j] <- (A[, , j] - mu[j]) / s[j]; A }

  key   <- paste(save_tag, K, N_FIT, MIN_OBS, W, p, COMMON_INTERCEPT, STANDARDIZE, sep = "|")
  prev  <- .afem_cache[[key]]
  refit <- is.null(prev) || REFIT_EVERY <= 1L || t_end < prev$t_fit ||
           (t_end - prev$t_fit) >= REFIT_EVERY
  cache_file <- if (!is.null(FIT_CACHE_DIR))
    file.path(FIT_CACHE_DIR, sprintf("fit_t%04d.rds", t_end)) else NULL
  if (refit && !is.null(cache_file) && file.exists(cache_file)) {
    # a fit for this month computed earlier (e.g. in parallel) with the same code
    prev  <- readRDS(cache_file)
    .afem_cache[[key]] <- prev
    refit <- FALSE
  }
  if (refit) {
    elig <- which(rowSums(obs) >= MIN_OBS)
    if (length(elig) < K * (p + 2L)) return(NULL)
    set.seed(seed + t_end)
    fit_idx <- if (length(elig) > N_FIT) sort(sample(elig, N_FIT)) else elig
    Yf <- Y_hist[fit_idx, , drop = FALSE]; Yf[!obs[fit_idx, ]] <- NA
    y_scale <- stats::sd(Yf, na.rm = TRUE)
    if (!is.finite(y_scale) || y_scale <= 0) y_scale <- 1
    nf <- length(fit_idx)
    Xs_f <- std(X_hist[fit_idx, , , drop = FALSE])
    if (COMMON_INTERCEPT) {
      Xf <- Xs_f
      Zf <- array(1, dim = c(nf, W, 1L))
    } else {
      Xf <- array(1, dim = c(nf, W, p + 1L)); Xf[, , -1L] <- Xs_f
      Zf <- NULL
    }
    afem_fun <- if (FAST) DMOE::adaptive_fusion_em_fast else DMOE::adaptive_fusion_em
    fit <- do.call(afem_fun,
                   c(list(Y = Yf / y_scale, X = Xf, Z = Zf, K = K, verbose = FALSE),
                     AFEM_ARGS))
    G <- fit$Gamma * y_scale                       # K x W x p (or p+1)
    if (is.null(G) || anyNA(G[, W, ])) return(NULL)
    if (COMMON_INTERCEPT) {                         # put a zero group intercept in front
      G2 <- array(0, dim = c(K, W, p + 1L)); G2[, , -1L] <- G; G <- G2
    }
    prev <- list(t_fit = t_end, Gamma = G, fit_idx = fit_idx,
                 alpha = if (COMMON_INTERCEPT) fit$alpha * y_scale else NULL)
    .afem_cache[[key]] <- prev
    if (!is.null(cache_file)) {
      dir.create(FIT_CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
      saveRDS(prev, cache_file)
    }
  }
  G <- prev$Gamma
  w_avg  <- seq(max(1L, W - K_AVG + 1L), W)
  shift  <- t_end - prev$t_fit
  w_map  <- pmin(seq_len(W) + shift, W)
  # group coefficients (standardised scale): mean over the fit's last K_AVG
  # months, as in est_afem (kept fixed until the next refit)
  beta_std <- t(vapply(seq_len(K), function(k)
    colMeans(G[k, w_avg, , drop = FALSE][1L, , , drop = TRUE]),
    numeric(p + 1L)))                               # K x (p+1)

  ## assignment on standardised X, residuals demeaned within each month
  w_asg <- seq(max(1L, W - ASSIGN_WIN + 1L), W)
  sse <- matrix(0, n_firms, K); cnt <- integer(n_firms)
  for (w in w_asg) {
    ok <- obs[, w]
    if (sum(ok) < 2L) next
    Xw <- cbind(1, sweep(sweep(matrix(X_hist[ok, w, ], nrow = sum(ok)), 2L, mu, "-"), 2L, s, "/"))
    for (k in seq_len(K)) {
      e <- Y_hist[ok, w] - Xw %*% G[k, w_map[w], ]
      sse[ok, k] <- sse[ok, k] + (e - mean(e))^2
    }
    cnt[ok] <- cnt[ok] + 1L
  }
  cls <- rep(NA_integer_, n_firms); has <- cnt > 0L
  cls[has] <- max.col(-sse[has, , drop = FALSE], ties.method = "first")

  ## back to the raw scale of X
  beta_raw <- beta_std
  beta_raw[, -1L] <- sweep(beta_std[, -1L, drop = FALSE], 2L, s, "/")
  beta_raw[, 1L]  <- beta_std[, 1L] - as.numeric(beta_std[, -1L, drop = FALSE] %*% (mu / s))

  beta_out <- matrix(NA_real_, n_firms, p + 1L)
  beta_out[has, ] <- beta_raw[cls[has], , drop = FALSE]
  result <- list(beta = beta_out, seg = cls, beta_k = beta_raw, beta_k_std = beta_std,
                 refit = refit, t_fit = prev$t_fit, n_fit = length(prev$fit_idx),
                 K = K, t_end = t_end, strategy = save_tag)
  .save_strategy_rds(result, save_dir, save_tag, t_end)
  result
}
