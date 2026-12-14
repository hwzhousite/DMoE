##############################################################################
#  FlexTimewise.R  (auto-converted from src/FlexTimewise.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 1495-1777 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("FlexTimewise")` loads them in the right order.

# ==== METHOD 9 — DISCRETE-TIME FLEXMIX ======================================

#' Fit a K-component mixture-of-regressions independently at each time point t,
#' then align component labels sequentially across time via Hungarian matching.
#'
#' Algorithm:
#'   For each t = 1, ..., m:
#'     1. Build the cross-sectional design matrix W_t = [Z_t | X_t] (n_obs x (r+p))
#'        for all subjects observed at t.  When Z = NULL, W_t = X_t.
#'     2. Fit a K-component FlexMix mixture-of-regressions:
#'          Y_it ~ N( w_it' beta_k, sigma_k^2 )  with mixing weights pi_k
#'        using the no-intercept formula  y ~ W - 1.
#'     3. Record hard cluster assignments and per-component coefficient vectors.
#'     4. Align component labels to the previous time point via Hungarian
#'        matching on the K x K co-occurrence table (rolling reference).
#'        Simultaneously permute the coefficient matrix to stay consistent.
#'
#'   After the time loop:
#'     5. Forward/backward-fill NA labels (time points with too few obs or
#'        degenerate fits) using each subject's nearest observed time.
#'     6. Majority-vote across time -> subject_group.
#'     7. gamma_hat[k, t] = L2 norm of the X-block of the group-k coefficient
#'        at time t (consistent with all other baselines that use X only for
#'        the trajectory scalar; Z coefficients are returned separately as alpha).
#'
#' Degeneracy handling: if FlexMix collapses to one component at time t,
#' labels are carried forward from t-1 (or randomly seeded at t=1).
#' The degenerate flag vector records which time points were affected.
#'
#' @param Y        n x m outcome matrix  (NAs allowed)
#' @param X        n x m x p heterogeneous covariate array
#' @param Z        n x m x r homogeneous covariate array  (NULL = omit)
#' @param K        number of mixture components
#' @param lambda_z unused; kept for interface compatibility
#' @param iter_max max FlexMix EM iterations per time point  (default 200)
#' @param min_prior minimum component prior weight; components below this are
#'                  pruned by FlexMix  (default 0.05)
#' @param min_obs_t minimum observed subjects at t to attempt fitting (default K+1)
#'
#' @return list(subject_group [n], gamma_hat [K x m], group_matrix [n x m],
#'              alpha [m x r] | NULL, degenerate [m], time_sec)
#' @param ... Further arguments (see source).
#' @export
fit_flex_timewise <- function(Y, X, Z = NULL, K = 2L,
                              lambda_z  = 1e-4,   # unused; interface compat.
                              iter_max  = 200L,
                              min_prior = 0.05,
                              min_obs_t = NULL,
                              ...) {

  n <- nrow(Y); m <- ncol(Y)
  p <- dim(X)[3L]
  r <- if (!is.null(Z)) dim(Z)[3L] else 0L
  if (is.null(min_obs_t)) min_obs_t <- K + 1L

  t0          <- proc.time()[["elapsed"]]
  group_mat   <- matrix(NA_integer_, n, m)   # per-subject per-time labels
  coef_arr    <- array(NA_real_, c(K, m, p + r))  # K x m x (p+r) coefficients
  degenerate  <- logical(m)

  # BUG FIX 1: S4 constructor — no namespace prefix on new()
  fm_ctrl <- new("FLXcontrol",
                 iter.max  = iter_max,
                 minprior  = min_prior,
                 verbose   = 0L)

  # ── Pass 1: fit mixture regression at each t independently ───────────────
  for (t in seq_len(m)) {

    y_t <- Y[, t]

    # Build W_t = [Z_t | X_t]  (n x (r+p)); select complete cases
    W_t   <- if (r > 0L) cbind(matrix(Z[, t, ], n, r),
                               matrix(X[, t, ], n, p))
    else         matrix(X[, t, ], n, p)
    obs   <- which(!is.na(y_t) & rowSums(is.na(W_t)) == 0L)
    n_obs <- length(obs)

    if (n_obs < min_obs_t) {
      degenerate[t] <- TRUE
      next
    }

    y_obs <- y_t[obs]
    W_obs <- W_t[obs, , drop = FALSE]

    fit_t <- tryCatch(
      flexmix::flexmix(y_obs ~ W_obs - 1, k = K, control = fm_ctrl),
      error = function(e) NULL
    )

    # BUG FIX 2: degeneracy check — use @k slot, not flexmix::length()
    is_degen <- is.null(fit_t) || fit_t@k < K

    if (is_degen) {
      degenerate[t] <- TRUE
      if (t > 1L && any(!is.na(group_mat[obs, t - 1L]))) {
        group_mat[obs, t] <- group_mat[obs, t - 1L]
        coef_arr[, t, ]   <- coef_arr[, t - 1L, ]
      } else {
        group_mat[obs, t] <- as.integer(
          sample(rep(seq_len(K), length.out = n_obs))
        )
        coef_arr[, t, ] <- 0
      }
      next
    }

    # ── Non-degenerate: extract assignments and coefficients ─────────────
    degenerate[t]     <- FALSE
    group_mat[obs, t] <- as.integer(flexmix::clusters(fit_t))

    # BUG FIX 3: flexmix::parameters() appends sigma at the end of each
    # component vector. Strip to the first (p + r) entries (covariate coefs).
    coef_t <- sapply(seq_len(K), function(k) {
      cv <- as.numeric(flexmix::parameters(fit_t, component = k))
      cv[seq_len(p + r)]   # drop trailing sigma
    })
    # coef_t is (p+r) x K; transpose to K x (p+r) for coef_arr
    coef_arr[, t, ] <- t(coef_t)

    # ── Rolling Hungarian alignment to t-1 ───────────────────────────────
    if (t > 1L && any(!is.na(group_mat[obs, t - 1L]))) {
      prev <- group_mat[obs, t - 1L]
      cur  <- group_mat[obs, t]
      ok   <- !is.na(prev) & !is.na(cur)

      if (any(ok)) {
        tab <- matrix(0L, K, K)
        for (i in which(ok))
          tab[prev[i], cur[i]] <- tab[prev[i], cur[i]] + 1L

        perm <- as.integer(clue::solve_LSAP(tab, maximum = TRUE))

        # BUG FIX 4: remap labels without in-place aliasing
        remapped <- rep(NA_integer_, length(cur))
        for (k in seq_len(K))
          remapped[which(cur == perm[k])] <- k
        group_mat[obs, t] <- remapped

        # BUG FIX 5: permute coefficient rows via temp copy (avoid aliasing)
        tmp <- coef_arr[perm, t, , drop = FALSE]
        coef_arr[, t, ] <- tmp
      }
    }
  }

  # ── Pass 2: fill NA time points (degenerate or insufficient obs) ─────────
  for (i in seq_len(n)) {
    na_t    <- which(is.na(group_mat[i, ]))
    valid_t <- which(!is.na(group_mat[i, ]))
    if (length(valid_t) == 0L) { group_mat[i, ] <- 1L; next }
    for (t in na_t)
      group_mat[i, t] <- group_mat[i, valid_t[which.min(abs(valid_t - t))]]
  }

  # ── Pass 3: majority-vote -> subject_group ───────────────────────────────
  subject_group <- .majority_vote(group_mat, K)

  # ── gamma_hat: L2 norm of X-block of group-mean coefficient at each t ────
  # Coefficient layout in coef_arr[k, t, ]: first r entries = Z block,
  # next p entries = X block.
  x_idx     <- r + seq_len(p)           # column indices for X covariates
  gamma_hat    <- matrix(NA_real_, K, m)
  # Build beta_hat_arr as n x m x p directly (no intermediate K x m x p array)
  # subject i gets the coefficient vector of their assigned group at each t
  beta_hat_arr  <- array(NA_real_, dim = c(n, m, p))  # n x m x p
  Gamma_hat     <- array(NA_real_, dim = c(K, m, p))  # K x m x p estimated group trajectories
  for (k in seq_len(K))
    for (t in seq_len(m)) {
      cv <- coef_arr[k, t, x_idx]
      if (any(is.na(cv))) next
      gamma_hat[k, t]     <- if (p == 1L) cv[1L] else sqrt(sum(cv^2))
      Gamma_hat[k, t, ] <- cv
    }

  # ── alpha: m x r matrix of mean Z-block coefficients across components ───
  alpha <- NULL
  if (r > 0L) {
    z_idx <- seq_len(r)
    alpha <- matrix(NA_real_, m, r)
    for (t in seq_len(m)) {
      # Weight by group sizes at this time point
      sz  <- tabulate(group_mat[, t], nbins = K)
      wts <- sz / max(sum(sz), 1L)
      a_t <- numeric(r)
      for (k in seq_len(K))
        a_t <- a_t + wts[k] * coef_arr[k, t, z_idx]
      if (all(is.finite(a_t))) alpha[t, ] <- a_t
    }
  }

  # Canonicalise component ordering: sort by ascending mean trajectory
  can <- .canonicalise_components(gamma_hat, subject_group, group_mat, K)

  # Broadcast: permute Gamma_hat to canonical order, then expand to n x m x p
  gamma_k_can <- Gamma_hat[can$perm, , , drop = FALSE]  # K x m x p, canonical order
  for (i in seq_len(n))
    beta_hat_arr[i, , ] <- gamma_k_can[can$subject_group[i], , ]

  list(
    subject_group = can$subject_group,
    gamma_hat     = can$gamma_hat,
    Gamma_hat     = gamma_k_can,     # K x m x p estimated group trajectories
    beta_hat_arr  = beta_hat_arr,
    group_matrix  = can$group_matrix,
    alpha         = alpha,
    degenerate    = degenerate,
    time_sec      = proc.time()[["elapsed"]] - t0
  )
}


# Timewise label alignment for per-t mixture fits (MoR TC).
# At each t, exhaustively search the K! permutations matching fitted rows to
# TRUE gamma rows in the full p-dimensional space; among permutations within
# rel_tol of the per-t minimum cost, prefer the one used at t-1 (continuity
# through merged/crossing phases, where the assignment is otherwise arbitrary).
#
# Direction convention: perm[a] = b means fitted row a matches truth row b.
#   - Reordering the fitted ARRAY into truth order uses order(perm):
#       Gamma_new[, t, ] = Gamma[order(perm), t, ]
#   - Relabelling fitted LABELS uses perm directly:  lbl_new = perm[lbl]
#' align_timewise_gamma
#'
#' See the comments above this function in the source file
#' (\code{R/FlexTimewise.R}) for the algorithm description.
#'
#' @param fit See source (default in usage).
#' @param dat See source (default in usage).
#' @param rel_tol See source (default in usage).
#' @export
align_timewise_gamma <- function(fit, dat, rel_tol = 1e-8) {
  Gt <- if (!is.null(dat$Gamma_true)) dat$Gamma_true else dat$G
  Gm <- fit$Gamma
  if (is.null(Gt) || is.null(Gm)) return(fit)
  if (length(dim(Gt)) == 2L) Gt <- array(Gt, c(dim(Gt), 1L))   # K x M -> K x M x 1

  p_use <- min(dim(Gm)[3L], dim(Gt)[3L])
  # [FIX 2026-11-28] K and M were read from the global environment;
  # take them from the fitted array instead.
  K <- dim(Gm)[1L]; M <- dim(Gm)[2L]
  perms <- .all_perms(K)
  prev  <- seq_len(K)
  perm_by_t <- matrix(NA_integer_, M, K)

  for (tt in seq_len(M)) {
    # cost of assigning fitted row a to truth row b at this t (full p-space)
    cost <- matrix(NA_real_, K, K)
    for (a in seq_len(K))
      for (b in seq_len(K))
        cost[a, b] <- sum((Gm[a, tt, seq_len(p_use)] -
                             Gt[b, tt, seq_len(p_use)])^2, na.rm = TRUE)

    vals <- vapply(perms, function(pp)
      sum(cost[cbind(seq_len(K), pp)]), numeric(1))
    v_min <- min(vals)
    tied  <- which(vals <= v_min * (1 + rel_tol) + rel_tol)

    # among (near-)ties, pick the permutation most consistent with t-1
    pick <- tied[which.max(vapply(tied, function(j)
      sum(perms[[j]] == prev), numeric(1)))]
    perm <- perms[[pick]]

    perm_by_t[tt, ] <- perm
    inv <- order(perm)                       # array reindexing: order(perm)
    Gm[, tt, ] <- Gm[inv, tt, , drop = FALSE]

    # relabel per-t soft/hard assignments if the fit carries them
    if (!is.null(fit$tau) && length(dim(fit$tau)) == 3L)
      fit$tau[, tt, ] <- fit$tau[, tt, inv, drop = FALSE]
    if (!is.null(fit$labels_t) && is.matrix(fit$labels_t))
      fit$labels_t[, tt] <- perm[fit$labels_t[, tt]]

    prev <- perm
  }

  fit$Gamma     <- Gm
  fit$perm_by_t <- perm_by_t                 # keep for diagnostics
  fit
}


# All permutations of 1..K_ as a list of integer vectors (K_! total).
.all_perms <- function(K_) {
  if (K_ == 1L) return(list(1L))
  out <- list()
  for (i in seq_len(K_)) {
    sub  <- .all_perms(K_ - 1L)
    rest <- setdiff(seq_len(K_), i)
    for (s in sub) out[[length(out) + 1L]] <- c(i, rest[s])
  }
  out
}

