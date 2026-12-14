##############################################################################
#  AFEM.R  (auto-converted from src/AFEM.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Canonical AFEM implementation. Source: `weekly/2026July5/2_EM_algorithm.R`, with the paper-alignment changes below. This is the
# revision with FIX-1 to FIX-4 (correct p-fast ADMM constraint map, m x r alpha
# initialisation, NA-safe E-step window, final log-likelihood returned).

# **Paper alignment (2026-11-24).** Five changes, marked `[PAPER-n]` in the code,
# make this file match the Methodology section of the JMLR draft:

# 1. E-step: the box window of half-width `delta` is replaced by an
#    Epanechnikov kernel `K(v) = max(0, 1 - (v/delta)^2)` (so `K(0) = 1` and
#    lags with `|v| >= delta` get weight 0). Default `delta` is now 3 (was 2).
# 2. Mixing weights are time-varying: `pi_{k,t}` is the mean of `psi[i,t,k]`
#    over units observed at t, floored at 1e-12 and renormalised. They enter
#    the E-step and the log-likelihood. The returned `pi_vec` is K x m.
# 3. The `alpha_t` update weights each `(i, k)` term by `psi_itk / sigma2_k`
#    (previous `sigma2`) and uses the component residual
#    `Y - x' Gamma_pilot[k, t, ]`.
# 4. In the `Theta_k` subproblem, `A_k` and `b_k` are divided by the previous
#    `sigma2_k`; the ridge `lambda` and fusion `lambda_f` are unchanged.
# 5. (Issue 7) Merge detection uses absolute thresholds `gap < gap_thr` and
#    `W > w_thr` with defaults 0.1 and 0.5; the 20%/80% quantile rule is gone.

# Hard fusion still uses the overall group shares `sum psi / total`.
# The pre-change file is the `weekly/2026July5/2_EM_algorithm.R` version.

# The last chunk, `afem_standardize_output()`, is new. It adds the fields the
# NIPS2026 S1-S3 scripts read (`Gamma_hat`, `gamma_hat_arr`, `beta_hat_arr`),
# using the same rule as `.adapt_fit()` in the July21 grid script:
# `beta_hat_arr[i, , ] = Gamma[subject_group[i], , ]`.

# ============================================================
# Adaptive Fusion EM for Dynamic Mixture of Experts
#        with L1 Fusion Penalty (ADMM) + Hard Fusion Snap
#
# Extended model with HOMOGENEOUS (Z) and HETEROGENEOUS (X) covariates:
#
#   Y_it | z_ik=1  ~  N( z_it' * alpha_t  +  x_it' * beta_t^(k),  sigma_k^2 )
#
#   where:
#     Z      : n x m x r  covariate array with SHARED time-varying coefficient
#     X      : n x m x p  covariate array with GROUP-SPECIFIC coefficient
#     alpha  : m x r matrix — homogeneous coefficient; row t is alpha_t (length r)
#              (same across all groups; updated per-time-point in the M-step)
#     beta_t^(k) = Theta_k * b(t)   (B-spline parameterization, K x m x p)
#
# The E-step residualizes Y by Z*alpha (using alpha[t,] at each t) before
# computing soft responsibilities.
# The M-step jointly updates alpha (per-time-point WLS) and Theta_k (ADMM).
#
# If Z is NULL the model reduces to the original heterogeneous-only version.
#

# ==== CORRECTIONS APPLIED (this revision) ===================================

# --- CORRECTIONS APPLIED (this revision) -------------------------------
# [FIX-1] admm_l1_fusion: constraint map restored to the p-fast form
#         C_lt = kronecker(matrix(B[t,], nrow=1), diag(p)).
#         The data term builds theta via kronecker(B[t,], X[i,t,]), which is
#         p-fast; the previous kronecker(diag(p), matrix(B[t,],nrow=1)) is the
#         q-fast form and is wrong for p > 1. C_lt depends only on t, so the
#         per-t maps are precomputed once and reused across (l, t) pairs.
# [FIX-2] init_params: alpha initialized as m x r (was n x r via nrow(Y)).
# [FIX-3] E_step: window loop now also skips s where mu_list[[k]][i,s] is NA
#         (X missing while Y/Z observed), preventing NaN psi propagation.
# [FIX-4] adaptive_fusion_em: ll_prev updated before convergence break so the
#         returned loglik is the final value, not the previous iteration's.
# ------------------------------------------------------------------------

# [pkg] removed top-level: library(splines)  (now in DESCRIPTION Imports)

# ==== 1. B-SPLINE BASIS =====================================================

#' Build a B-spline basis over m equally-spaced points in [0,1]
#' @param m See source (default in usage).
#' @param df See source (default in usage).
#' @param degree See source (default in usage).
#' @export
make_bspline_basis <- function(m, df = 6, degree = 3) {
  time <- seq(0, 1, length.out = m)
  B    <- bs(time, df = df, degree = degree, intercept = TRUE)
  attr(B, "time") <- time
  B
}

#' Rebuild a B-spline basis given an explicit interior knot vector
#' @param time See source (default in usage).
#' @param knots See source (default in usage).
#' @param degree See source (default in usage).
#' @export
rebuild_basis <- function(time, knots, degree = 3) {
  t_min <- min(time); t_max <- max(time)
  B <- bs(time,
          knots          = knots,
          degree         = degree,
          intercept      = TRUE,
          Boundary.knots = c(t_min, t_max))
  attr(B, "knots") <- knots
  attr(B, "time")  <- time
  B
}

# ==== 2. TRAJECTORY EVALUATION ==============================================

#' Compute the n x m heterogeneous mean matrix mu_het^(k) for component k
#' (contribution from X only; does NOT include Z*alpha)
#' @param Theta_k See source (default in usage).
#' @param B See source (default in usage).
#' @param X See source (default in usage).
#' @export
compute_mu_het <- function(Theta_k, B, X) {
  n <- dim(X)[1]; m <- dim(X)[2]
  mu <- matrix(NA_real_, n, m)
  for (t in seq_len(m)) {
    beta_t <- as.numeric(Theta_k %*% B[t, ])
    if (any(!is.finite(beta_t))) next          # skip if Theta_k is degenerate
    for (i in seq_len(n)) {
      if (any(is.na(X[i, t, ]))) next
      mu[i, t] <- sum(X[i, t, ] * beta_t)
    }
  }
  mu
}

#' Compute the n x m homogeneous contribution Z * alpha
#' where alpha is an m x r matrix (time-varying); at each t uses alpha[t, ].
#' Returns NULL if Z or alpha is NULL.
#' @param Z See source (default in usage).
#' @param alpha See source (default in usage).
#' @export
compute_mu_hom <- function(Z, alpha) {
  if (is.null(Z) || is.null(alpha)) return(NULL)
  n <- dim(Z)[1]; m <- dim(Z)[2]
  mu_z <- matrix(0, n, m)
  for (t in seq_len(m)) {
    a_t <- alpha[t, ]
    if (any(!is.finite(a_t))) next          # skip degenerate alpha rows
    for (i in seq_len(n)) {
      if (any(is.na(Z[i, t, ]))) next
      mu_z[i, t] <- sum(Z[i, t, ] * a_t)
    }
  }
  mu_z
}

#' Extract the K x m x p trajectory array Gamma from Theta and basis
#' @param Theta See source (default in usage).
#' @param B See source (default in usage).
#' @export
compute_gamma <- function(Theta, B) {
  K <- length(Theta); m <- nrow(B); p <- nrow(Theta[[1]])
  Gamma <- array(NA_real_, dim = c(K, m, p))
  for (k in seq_len(K))
    for (t in seq_len(m))
      Gamma[k, t, ] <- as.numeric(Theta[[k]] %*% B[t, ])
  Gamma
}

# ==== 3. E-STEP  (windowed soft assignments, residualized on Z*alpha) =======

# [PAPER-1] Epanechnikov kernel normalised to K(0) = 1; zero for |v| >= delta.
# delta = 0 gives K(0) = 1 only (no smoothing).
#' epan_kernel
#'
#' See the comments above this function in the source file
#' (\code{R/AFEM.R}) for the algorithm description.
#'
#' @param v See source (default in usage).
#' @param delta See source (default in usage).
#' @export
epan_kernel <- function(v, delta) {
  if (delta <= 0) return(as.numeric(v == 0))
  pmax(0, 1 - (v / delta)^2)
}

# [PAPER-2] Mixing weights are time-varying: K x m matrix pi_{k,t}.
# A length-K vector (time-constant weights) is broadcast across t.
.as_pi_mat <- function(pi_vec, K, m) {
  if (is.matrix(pi_vec)) return(pi_vec)
  matrix(pi_vec, nrow = K, ncol = m)
}

#' Compute soft assignment weights psi_{itk}
#'
#' The E-step works on the residual  R_it = Y_it - z_it' * alpha
#' so that heterogeneous components model only the X-driven variation.
#'
#' @param Y       n x m outcome matrix
#' @param X       n x m x p heterogeneous covariate array
#' @param Z       n x m x r homogeneous covariate array (or NULL)
#' @param alpha   m x r matrix of time-varying homogeneous coefficients (or NULL)
#' @param B       m x q basis matrix
#' @param Theta   list of K  p x q matrices
#' @param sigma2  length-K variance vector
#' @param pi_vec  length-K mixing weight vector
#' @param delta   Epanechnikov kernel bandwidth (> 0, need not be an integer);
#'                cells with |t-s| >= delta get weight 0
#' @return n x m x K array of soft weights in [0,1]
#' @export
E_step <- function(Y, X, Z = NULL, alpha = NULL,
                   B, Theta, sigma2, pi_vec, delta = 3L) {
  n <- nrow(Y); m <- ncol(Y); K <- length(Theta)
  # [PAPER-2] pi_vec is K x m (pi_{k,t}); a length-K vector is broadcast
  pi_mat <- .as_pi_mat(pi_vec, K, m)
  # Only integer lags |t - s| < delta get positive weight, so the window
  # half-width is L = ceiling(delta) - 1; this also handles non-integer delta.
  L      <- if (delta > 0) max(0L, as.integer(ceiling(delta)) - 1L) else 0L
  kw_lag <- epan_kernel(-L:L, delta)            # kernel weight for lag t - s
  
  # residualize Y on homogeneous part using alpha[t, ] at each time point
  mu_z <- compute_mu_hom(Z, alpha)
  R    <- if (is.null(mu_z)) Y else Y - mu_z
  
  mu_list <- lapply(seq_len(K), function(k) compute_mu_het(Theta[[k]], B, X))
  psi     <- array(NA_real_, dim = c(n, m, K))
  
  for (i in seq_len(n)) {
    for (t in seq_len(m)) {
      if (is.na(R[i, t])) next
      t_low  <- max(1L, t - L)
      t_high <- min(m,  t + L)
      logp   <- numeric(K)
      for (k in seq_len(K)) {
        ll <- 0
        for (s in t_low:t_high) {
          # [FIX-3] also skip s where the het mean is NA (X missing at (i,s))
          if (is.na(R[i, s]) || is.na(mu_list[[k]][i, s])) next
          # [PAPER-1] Epanechnikov kernel K(v) = max(0, 1 - (v/delta)^2),
          # normalised to K(0) = 1 (replaces the box window)
          kw <- kw_lag[t - s + L + 1L]
          if (kw <= 0) next
          ll <- ll + kw * dnorm(R[i, s], mu_list[[k]][i, s],
                                sqrt(sigma2[k]), log = TRUE)
        }
        logp[k] <- log(pi_mat[k, t] + 1e-12) + ll
      }
      logp        <- logp - max(logp)
      psi[i, t, ] <- exp(logp) / sum(exp(logp))
    }
  }
  psi
}

# ==== 4. ADAPTIVE FUSION WEIGHTS  (neighbor-only Gaussian kernel) ===========

#' Compute pairwise fusion weights w_{t,kl}
#' @param Gamma See source (default in usage).
#' @param h See source (default in usage).
#' @param delta See source (default in usage).
#' @export
compute_fusion_weights <- function(Gamma, h = 1, delta = 3L) {
  K <- dim(Gamma)[1]; m <- dim(Gamma)[2]
  
  gap <- array(0, dim = c(K, K, m))
  for (s in seq_len(m))
    for (k in seq_len(K))
      for (l in seq_len(k - 1)) {
        d            <- sqrt(sum((Gamma[k, s, ] - Gamma[l, s, ])^2))
        gap[k, l, s] <- d
        gap[l, k, s] <- d
      }
  
  W <- array(0, dim = c(K, K, m))
  for (t in seq_len(m)) {
    nbr <- setdiff(max(1L, t - delta):min(m, t + delta), t)
    for (k in seq_len(K))
      for (l in seq_len(k - 1)) {
        D_tkl      <- if (length(nbr) == 0) gap[k, l, t] else mean(gap[k, l, nbr])
        w_val      <- exp(-D_tkl^2 / h^2)
        W[k, l, t] <- w_val
        W[l, k, t] <- w_val
      }
  }
  W
}

# ==== 5a. L1 FUSION ADMM SOLVER  (unchanged — operates on X part only) ======

#' Soft-thresholding proximal operator for L1 norm
#' @param v See source (default in usage).
#' @param w See source (default in usage).
#' @param rho See source (default in usage).
#' @export
prox_l1 <- function(v, w, rho) {
  thr <- w / rho
  sign(v) * pmax(abs(v) - thr, 0)
}

#' ADMM solver for one component k under L1 fusion penalty
#' @param A_k See source (default in usage).
#' @param b_k See source (default in usage).
#' @param B See source (default in usage).
#' @param p See source (default in usage).
#' @param K See source (default in usage).
#' @param k See source (default in usage).
#' @param Gamma_pilot See source (default in usage).
#' @param W See source (default in usage).
#' @param lambda See source (default in usage).
#' @param lambda_f See source (default in usage).
#' @param rho See source (default in usage).
#' @param max_iter See source (default in usage).
#' @param tol_admm See source (default in usage).
#' @export
admm_l1_fusion <- function(A_k, b_k, B, p, K, k,
                           Gamma_pilot, W,
                           lambda   = 1e-6,
                           lambda_f = 0.1,
                           rho      = 1.0,
                           max_iter = 200L,
                           tol_admm = 1e-4) {
  m <- nrow(B); q <- ncol(B); d <- p * q
  
  # [FIX-1] Constraint maps in the p-fast ordering, matching the data term
  # phi_it = kronecker(B[t,], X[i,t,]) and matrix(theta, nrow=p, ncol=q).
  # C_t theta = Theta %*% B[t,] = Gamma[k,t,]  requires
  #   C_t = [B_{t1} I_p | B_{t2} I_p | ... | B_{tq} I_p]
  # i.e. kronecker(matrix(B[t,], nrow=1), diag(p)).
  # C depends only on t, so precompute once (hoisted out of the (l,t) loop).
  C_list <- lapply(seq_len(m), function(t)
    kronecker(matrix(B[t, ], nrow = 1), diag(p)))
  
  pairs <- list()
  for (l in seq_len(K)) {
    if (l == k) next
    kk <- max(k, l); ll <- min(k, l)
    for (t in seq_len(m)) {
      w_tkl <- W[kk, ll, t]
      if (w_tkl <= 0) next
      pairs[[length(pairs) + 1]] <- list(
        C = C_list[[t]],
        d = Gamma_pilot[l, t, ],
        w = lambda_f * w_tkl
      )
    }
  }
  
  if (length(pairs) == 0) {
    A_reg <- A_k + lambda * diag(d)
    return(as.numeric(tryCatch(
      solve(A_reg, b_k),
      error = function(e) rep(0, d)
    )))
  }
  
  CtC_sum <- Reduce("+", lapply(pairs, function(pr) rho * crossprod(pr$C)))
  A_aug   <- A_k + lambda * diag(d) + CtC_sum
  A_chol  <- tryCatch(chol(A_aug), error = function(e) NULL)
  
  theta <- rep(0, d)
  z     <- lapply(pairs, function(pr) rep(0, p))
  u     <- lapply(pairs, function(pr) rep(0, p))
  
  for (iter in seq_len(max_iter)) {
    theta_old <- theta
    
    rhs <- b_k
    for (j in seq_along(pairs)) {
      pr  <- pairs[[j]]
      rhs <- rhs + as.numeric(
        t(pr$C) %*% (rho * (z[[j]] + pr$d) - u[[j]])
      )
    }
    theta <- if (!is.null(A_chol)) {
      # two triangular solves: cheaper and better conditioned than chol2inv
      as.numeric(backsolve(A_chol,
                           backsolve(A_chol, rhs, transpose = TRUE)))
    } else {
      as.numeric(tryCatch(solve(A_aug, rhs), error = function(e) theta_old))
    }
    
    z_old <- z
    for (j in seq_along(pairs)) {
      pr     <- pairs[[j]]
      v_j    <- as.numeric(pr$C %*% theta) - pr$d + u[[j]] / rho
      z[[j]] <- prox_l1(v_j, pr$w, rho)
    }
    
    for (j in seq_along(pairs)) {
      pr     <- pairs[[j]]
      u[[j]] <- u[[j]] + rho * (as.numeric(pr$C %*% theta) - pr$d - z[[j]])
    }
    
    primal_res <- sqrt(sum(unlist(lapply(seq_along(pairs), function(j) {
      pr <- pairs[[j]]
      sum((as.numeric(pr$C %*% theta) - pr$d - z[[j]])^2)
    }))))
    dual_res <- sqrt(sum(unlist(lapply(seq_along(pairs), function(j) {
      pr <- pairs[[j]]
      sum((rho * as.numeric(t(pr$C) %*% (z[[j]] - z_old[[j]])))^2)
    }))))
    
    if (primal_res < tol_admm && dual_res < tol_admm) break
  }
  
  theta
}

# ==== 5b. POST-ADMM HARD FUSION SNAP ========================================

#' Hard-fuse trajectory pairs whose estimated gap falls below fuse_thr
#' @param Theta See source (default in usage).
#' @param Gamma See source (default in usage).
#' @param B See source (default in usage).
#' @param pi_vec See source (default in usage).
#' @param fuse_thr See source (default in usage).
#' @export
hard_fuse_trajectories <- function(Theta, Gamma, B, pi_vec, fuse_thr) {
  K <- dim(Gamma)[1]; m <- dim(Gamma)[2]; p <- dim(Gamma)[3]
  q <- ncol(B)
  
  fused_pairs <- list()
  
  for (k in seq_len(K)) {
    for (l in seq_len(k - 1)) {
      
      fused_t <- integer(0)
      
      for (t in seq_len(m)) {
        gap_kl <- sqrt(sum((Gamma[k, t, ] - Gamma[l, t, ])^2))
        if (gap_kl >= fuse_thr) next
        
        w_k  <- pi_vec[k]; w_l <- pi_vec[l]
        blend         <- (w_k * Gamma[k, t, ] + w_l * Gamma[l, t, ]) /
          (w_k + w_l)
        Gamma[k, t, ] <- blend
        Gamma[l, t, ] <- blend
        fused_t       <- c(fused_t, t)
      }
      
      if (length(fused_t) > 0)
        fused_pairs[[paste0("k", k, "_l", l)]] <-
          data.frame(k = k, l = l, t = fused_t)
    }
  }
  
  BtB_inv <- solve(crossprod(B) + 1e-10 * diag(q))
  pinv_B  <- BtB_inv %*% t(B)
  
  for (k in seq_len(K))
    Theta[[k]] <- t(pinv_B %*% Gamma[k, , ])
  
  # Recompute Gamma from the smoothed Theta so that the returned Gamma
  # is a genuine B-spline curve (smooth), not the pointwise-edited array.
  # Without this, Gamma retains the hard-fused pointwise values which are
  # jagged wherever blending was applied, and gamma_hat inherits that roughness.
  Gamma <- compute_gamma(Theta, B)
  
  list(Theta       = Theta,
       Gamma       = Gamma,
       fused_pairs = fused_pairs)
}

# ==== 5c. HOMOGENEOUS ALPHA UPDATE  (pooled WLS across all components) ======

#' Update the time-varying homogeneous coefficient matrix alpha (m x r)
#'
#' At each time point t, given current psi and Theta (hence mu_het), solves:
#'   alpha_t = argmin  sum_{i: obs_it, k}  psi_{itk} * (resid_it^(k) - z_it' alpha_t)^2
#'                   + lambda_z * ||alpha_t||^2
#' where resid_it^(k) = Y_it - x_it' beta_t^(k)  (psi-averaged het residual).
#'
#' This is a per-time-point ridge-WLS: each t is solved independently,
#' giving full temporal flexibility for the homogeneous effect.
#'
#' @param Y        n x m outcome matrix
#' @param Z        n x m x r homogeneous covariate array
#' @param psi      n x m x K soft-weight array
#' @param Gamma    K x m x p current trajectory array
#' @param X        n x m x p heterogeneous covariate array
#' @param lambda_z ridge penalty applied at each t independently
#' @param obs_mask n x m logical matrix of valid observations
#' @return m x r matrix; row t is alpha_hat_t
#' @param sigma2 See source (default in usage).
#' @export
update_alpha <- function(Y, Z, psi, Gamma, X,
                         lambda_z = 1e-4,
                         obs_mask = NULL,
                         sigma2   = NULL) {
  if (is.null(Z)) return(NULL)
  
  n <- dim(Z)[1]; m <- dim(Z)[2]; r <- dim(Z)[3]
  K <- dim(psi)[3]
  
  if (is.null(obs_mask)) {
    obs_mask <- !is.na(Y)
    for (pp in seq_len(dim(X)[3])) obs_mask <- obs_mask & !is.na(X[, , pp])
    for (rr in seq_len(r))         obs_mask <- obs_mask & !is.na(Z[, , rr])
  }
  
  alpha_mat <- matrix(0, m, r)   # m x r; one row per time point
  # [PAPER-3] weights psi_itk / sigma2_k with the previous sigma2;
  # sigma2 = NULL means equal variances (the old unweighted update)
  if (is.null(sigma2)) sigma2 <- rep(1, K)
  
  for (t in seq_len(m)) {
    ZtWZ_t <- matrix(0, r, r)
    ZtWv_t <- numeric(r)
    
    for (i in seq_len(n)) {
      if (!obs_mask[i, t]) next
      z_it <- Z[i, t, ]
      if (any(is.na(z_it))) next
      
      # [PAPER-3] alpha_t = (sum_i sum_k psi/sigma2_k z z' + lambda_z I)^{-1}
      #                     sum_i sum_k psi/sigma2_k z (Y - x' Gamma_pilot[k,t,])
      for (k in seq_len(K)) {
        w_itk <- psi[i, t, k]
        if (is.na(w_itk) || w_itk <= 0) next
        w_itk  <- w_itk / sigma2[k]
        res_k  <- Y[i, t] - sum(X[i, t, ] * Gamma[k, t, ])
        ZtWZ_t <- ZtWZ_t + w_itk * tcrossprod(z_it)
        ZtWv_t <- ZtWv_t + w_itk * z_it * res_k
      }
    }
    
    A_t <- ZtWZ_t + lambda_z * diag(r)
    alpha_mat[t, ] <- tryCatch(
      as.numeric(solve(A_t, ZtWv_t)),
      error = function(e) rep(0, r)
    )
  }
  
  alpha_mat   # m x r
}

# ==== 6. M-STEP WITH ADAPTIVE L1 FUSION + HARD FUSION SNAP + JOINT ALPHA UPDATE ===

#' M-step: update alpha, Theta, sigma2, pi via ridge + L1 fusion (ADMM)
#'         followed by hard fusion snap for sub-threshold gaps
#'
#' @param Y            n x m outcome matrix
#' @param X            n x m x p heterogeneous covariate array
#' @param Z            n x m x r homogeneous covariate array (or NULL)
#' @param B            m x q basis matrix
#' @param psi          n x m x K soft-weight array
#' @param alpha_cur    current m x r alpha matrix (or NULL)
#' @param sigma2_prev  length-K variances from the previous iteration, used to
#'                     weight the alpha update and scale the Theta_k loss
#'                     (NULL = all 1, i.e. unweighted)
#' @param Gamma_pilot  K x m x p trajectories from previous iteration
#' @param time         length-m time vector
#' @param lambda       ridge penalty for Theta
#' @param lambda_f     L1 fusion penalty strength
#' @param lambda_z     ridge penalty for alpha
#' @param h            Gaussian kernel bandwidth
#' @param delta        neighborhood half-width for fusion weights
#' @param fuse_thr     hard fusion gap threshold
#' @param gap_thr      merge detection gap threshold (absolute; default 0.1)
#' @param w_thr        merge detection weight threshold (absolute; default 0.5)
#' @param min_duration minimum consecutive steps for a merge region
#' @param sigma_min    floor on component variance
#' @param rho          ADMM augmented Lagrangian parameter
#' @param max_admm     maximum ADMM iterations per component
#' @param tol_admm     ADMM convergence tolerance
#' @return list(Theta, Gamma, alpha, sigma2, pi, merge_info, fused_pairs)
#' @export
M_step_fusion <- function(Y, X, Z = NULL, B, psi,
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
  
  # ---- Step A: update alpha (homogeneous part) ----
  # Uses current Gamma_pilot for het residuals; Z = NULL -> alpha stays NULL
  alpha_new <- update_alpha(
    Y        = Y,
    Z        = Z,
    psi      = psi,
    Gamma    = Gamma_pilot,
    X        = X,
    lambda_z = lambda_z,
    obs_mask = obs_mask,
    sigma2   = sigma2_prev
  )
  
  # ---- Step B: compute Z*alpha residual for het update ----
  mu_z <- compute_mu_hom(Z, alpha_new)
  
  # fusion weights from pilot trajectories
  W <- compute_fusion_weights(Gamma_pilot, h = h, delta = delta)
  
  Theta  <- vector("list", K)
  Gamma  <- array(NA_real_, dim = c(K, m, p))
  w_sums <- numeric(K)
  
  # ---- Step C: per-component ADMM solve on Z-residualized response ----
  for (k in seq_len(K)) {
    d     <- p * q
    A_k   <- matrix(0, d, d)
    b_k   <- numeric(d)
    w_sum <- 0
    
    for (i in seq_len(n))
      for (t in seq_len(m)) {
        if (!obs_mask[i, t]) next
        w_itk <- psi[i, t, k]
        if (is.na(w_itk) || w_itk <= 0) next
        
        # residualize Y on homogeneous part before het update
        y_resid <- Y[i, t]
        if (!is.null(mu_z)) y_resid <- y_resid - mu_z[i, t]
        
        phi_it <- kronecker(B[t, ], X[i, t, ])
        A_k    <- A_k + w_itk * tcrossprod(phi_it)
        b_k    <- b_k + w_itk * phi_it * y_resid
        w_sum  <- w_sum + w_itk
      }
    w_sums[k] <- w_sum
    # [PAPER-4] the Theta_k loss is the Gaussian negative log-likelihood, so
    # A_k and b_k are divided by the previous sigma2_k; lambda and lambda_f
    # are not rescaled
    A_k <- A_k / sigma2_prev[k]
    b_k <- b_k / sigma2_prev[k]
    
    theta_vec  <- admm_l1_fusion(
      A_k         = A_k,
      b_k         = b_k,
      B           = B,
      p           = p,
      K           = K,
      k           = k,
      Gamma_pilot = Gamma_pilot,
      W           = W,
      lambda      = lambda,
      lambda_f    = lambda_f,
      rho         = rho,
      max_iter    = max_admm,
      tol_admm    = tol_admm
    )
    Theta[[k]] <- matrix(theta_vec, nrow = p, ncol = q)
    
    for (t in seq_len(m))
      Gamma[k, t, ] <- as.numeric(Theta[[k]] %*% B[t, ])
  }
  
  # ---- Step D: hard fusion snap ----
  pi_cur <- sapply(seq_len(K), function(k) sum(psi[, , k], na.rm = TRUE))
  pi_cur <- pmax(pi_cur / max(sum(pi_cur), 1e-12), 1e-12)
  
  hf    <- hard_fuse_trajectories(Theta, Gamma, B, pi_cur, fuse_thr)
  Theta <- hf$Theta
  Gamma <- hf$Gamma
  
  # ---- Step E: variance update (full model: Z*alpha + X*beta) ----
  sigma2 <- numeric(K)
  for (k in seq_len(K)) {
    rss <- 0
    for (i in seq_len(n))
      for (t in seq_len(m)) {
        if (!obs_mask[i, t]) next
        w_itk <- psi[i, t, k]
        if (is.na(w_itk) || w_itk <= 0) next
        mu_het_it <- sum(X[i, t, ] * Gamma[k, t, ])
        mu_hom_it <- if (!is.null(mu_z)) mu_z[i, t] else 0
        rss <- rss + w_itk * (Y[i, t] - mu_hom_it - mu_het_it)^2
      }
    sigma2[k] <- max(rss / max(w_sums[k], 1e-12), sigma_min)
  }
  
  # ---- Step F: mixing proportions ----
  # [PAPER-2] time-varying pi_{k,t}: mean of psi[i,t,k] over units observed
  # at t, floored at 1e-12 and renormalised over k. A period with no observed
  # unit gets the overall shares.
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
  
  # ---- Step G: merge detection on fused Gamma ----
  merge_info <- detect_merge_regions(
    Gamma        = Gamma,
    W            = W,
    time         = time,
    gap_thr      = gap_thr,
    w_thr        = w_thr,
    min_duration = min_duration
  )
  
  list(Theta       = Theta,
       Gamma       = Gamma,
       alpha       = alpha_new,
       sigma2      = sigma2,
       pi          = pi_vec,
       merge_info  = merge_info,
       fused_pairs = hf$fused_pairs)
}

# ==== 7. MERGE DETECTION ====================================================

#' Detect merge regions for all component pairs
#' @param Gamma See source (default in usage).
#' @param W See source (default in usage).
#' @param time See source (default in usage).
#' @param gap_thr See source (default in usage).
#' @param w_thr See source (default in usage).
#' @param min_duration See source (default in usage).
#' @export
detect_merge_regions <- function(Gamma, W, time,
                                 gap_thr      = 0.1,
                                 w_thr        = 0.5,
                                 min_duration = 3L) {
  K <- dim(Gamma)[1]; m <- dim(Gamma)[2]
  
  gap_mat <- array(0, dim = c(K, K, m))
  for (t in seq_len(m))
    for (k in seq_len(K))
      for (l in seq_len(k - 1)) {
        d_kl             <- sqrt(sum((Gamma[k, t, ] - Gamma[l, t, ])^2))
        gap_mat[k, l, t] <- d_kl
        gap_mat[l, k, t] <- d_kl
      }
  
  # [PAPER-7] absolute thresholds (no quantiles): merged at t when
  # gap < gap_thr and W > w_thr. NULL falls back to the paper defaults.
  if (is.null(gap_thr)) gap_thr <- 0.1
  if (is.null(w_thr))   w_thr   <- 0.5
  
  raw_mat <- array(FALSE, dim = c(K, K, m))
  for (k in seq_len(K))
    for (l in seq_len(K)) {
      if (l == k) next
      kk <- max(k, l); ll_idx <- min(k, l)
      for (t in seq_len(m))
        raw_mat[k, l, t] <- (gap_mat[k, l, t] < gap_thr) &
          (W[kk, ll_idx, t]  > w_thr)
    }
  
  merge_mat <- array(FALSE, dim = c(K, K, m))
  for (k in seq_len(K))
    for (l in seq_len(k - 1)) {
      indicator <- raw_mat[k, l, ]
      if (!any(indicator)) next
      rle_res  <- rle(indicator)
      ends_r   <- cumsum(rle_res$lengths)
      starts_r <- c(1L, ends_r[-length(ends_r)] + 1L)
      kept     <- indicator
      for (r in seq_along(rle_res$values)) {
        if (!rle_res$values[r]) next
        if (rle_res$lengths[r] < min_duration)
          kept[starts_r[r]:ends_r[r]] <- FALSE
      }
      merge_mat[k, l, ] <- kept
      merge_mat[l, k, ] <- kept
    }
  
  merge_segs <- list()
  for (k in seq_len(K))
    for (l in seq_len(k - 1)) {
      indicator <- merge_mat[k, l, ]
      if (!any(indicator)) next
      rle_res  <- rle(indicator)
      ends_r   <- cumsum(rle_res$lengths)
      starts_r <- c(1L, ends_r[-length(ends_r)] + 1L)
      segs <- do.call(rbind, lapply(seq_along(rle_res$values), function(r) {
        if (!rle_res$values[r]) return(NULL)
        idx <- starts_r[r]:ends_r[r]
        data.frame(pair        = paste0("(", k, ",", l, ")"),
                   k           = k,
                   l           = l,
                   t_start     = time[starts_r[r]],
                   t_end       = time[ends_r[r]],
                   t_start_idx = starts_r[r],
                   t_end_idx   = ends_r[r],
                   duration    = length(idx),
                   mean_gap    = mean(gap_mat[k, l, idx]),
                   mean_w      = mean(W[k, l, idx]))
      }))
      if (!is.null(segs) && nrow(segs) > 0)
        merge_segs[[paste0("k", k, "_l", l)]] <- segs
    }
  
  list(gap_mat      = gap_mat,
       raw_mat      = raw_mat,
       merge_mat    = merge_mat,
       merge_segs   = merge_segs,
       gap_thr      = as.numeric(gap_thr),
       w_thr        = as.numeric(w_thr),
       min_duration = min_duration)
}

# ==== 8. ADAPTIVE KNOT PLACEMENT ============================================

#' Refine the B-spline basis by inserting knots at merge boundaries
#' @param Gamma See source (default in usage).
#' @param merge_info See source (default in usage).
#' @param time See source (default in usage).
#' @param B_current See source (default in usage).
#' @param Theta_current See source (default in usage).
#' @param degree See source (default in usage).
#' @param tol_knot See source (default in usage).
#' @param max_knots See source (default in usage).
#' @export
adapt_knots <- function(Gamma, merge_info, time,
                        B_current, Theta_current,
                        degree    = 3,
                        tol_knot  = 1e-3,
                        max_knots = 30L) {
  m       <- length(time)
  t_min   <- min(time); t_max <- max(time)
  tol_abs <- tol_knot * (t_max - t_min)
  
  candidate_knots <- numeric(0)
  for (seg_df in merge_info$merge_segs)
    for (r in seq_len(nrow(seg_df)))
      candidate_knots <- c(candidate_knots,
                           seg_df$t_start[r], seg_df$t_end[r])
  
  if (length(candidate_knots) == 0)
    return(list(B_new       = B_current,
                knots_new   = attr(B_current, "knots"),
                Theta_new   = Theta_current,
                knots_added = 0L))
  
  cur_knots <- sort(unique(attr(B_current, "knots")))
  if (is.null(cur_knots)) cur_knots <- numeric(0)
  
  all_knots <- sort(unique(c(cur_knots, candidate_knots)))
  all_knots <- all_knots[all_knots > t_min + tol_abs &
                           all_knots < t_max - tol_abs]
  
  if (length(all_knots) > 1) {
    keep      <- logical(length(all_knots))
    keep[1]   <- TRUE
    last_kept <- all_knots[1]
    for (j in 2:length(all_knots))
      if (all_knots[j] - last_kept >= tol_abs) {
        keep[j]   <- TRUE
        last_kept <- all_knots[j]
      }
    all_knots <- all_knots[keep]
  }
  
  if (length(all_knots) > max_knots)
    all_knots <- all_knots[round(seq(1, length(all_knots),
                                     length.out = max_knots))]
  
  knots_added <- length(all_knots) - length(cur_knots)
  
  B_new <- rebuild_basis(time, knots = all_knots, degree = degree)
  q_new <- ncol(B_new)
  
  BtB_inv    <- solve(crossprod(B_new) + 1e-10 * diag(q_new))
  pinv_B_new <- BtB_inv %*% t(B_new)
  
  K         <- length(Theta_current)
  Theta_new <- lapply(seq_len(K), function(k)
    t(pinv_B_new %*% Gamma[k, , ]))
  
  list(B_new       = B_new,
       knots_new   = all_knots,
       Theta_new   = Theta_new,
       knots_added = as.integer(knots_added))
}

# ==== 9. INITIALIZATION =====================================================

#' Initialize parameters via quantile-based group assignment
#'
#' alpha is initialized to an m x r zero matrix; the EM will estimate
#' it from the data via per-time-point ridge regression each M-step.
#'
#' @param Y  n x m outcome matrix
#' @param X  n x m x p heterogeneous covariate array
#' @param Z  n x m x r homogeneous covariate array (or NULL)
#' @param B  m x q basis matrix
#' @param K  number of components
#' @return list(Theta, alpha [m x r | NULL], sigma2, pi_vec)
#' @export
init_params <- function(Y, X, Z = NULL, B, K) {
  n <- nrow(Y); m <- ncol(Y); p <- dim(X)[3]; q <- ncol(B)
  # first ceiling(0.2 * m) periods, as in the paper
  early_cols  <- max(1L, min(m, as.integer(ceiling(m * 0.2))))
  y_start     <- rowMeans(Y[, seq_len(early_cols), drop = FALSE], na.rm = TRUE)
  y_start[!is.finite(y_start)] <- NA
  cuts        <- quantile(y_start, probs = seq(0, 1, length.out = K + 1),
                          na.rm = TRUE)
  if (anyDuplicated(cuts) == 0L) {
    grp_init <- as.integer(cut(y_start, breaks = cuts, include.lowest = TRUE))
  } else {
    # tied quantiles: split the units by rank into K groups of (almost)
    # equal size, ties broken by order
    n_ok     <- sum(!is.na(y_start))
    rk       <- rank(y_start, ties.method = "first", na.last = "keep")
    grp_init <- as.integer(pmin(K, ceiling(K * rk / max(n_ok, 1L))))
  }
  grp_init[is.na(grp_init)] <- 1L
  
  Theta <- vector("list", K)
  for (k in seq_len(K)) {
    idx_k <- which(grp_init == k)
    if (length(idx_k) < 3) idx_k <- seq_len(n)
    rows <- list(); ys <- c()
    for (i in idx_k)
      for (t in seq_len(m)) {
        if (is.na(Y[i, t]) || any(is.na(X[i, t, ]))) next
        rows[[length(rows) + 1]] <- as.numeric(outer(X[i, t, ], B[t, ]))
        ys <- c(ys, Y[i, t])
      }
    if (length(ys) < 2) { Theta[[k]] <- matrix(0, p, q); next }
    Des        <- do.call(rbind, rows)
    pen        <- 1e-2 * diag(ncol(Des))
    coef       <- tryCatch(solve(crossprod(Des) + pen, t(Des) %*% ys),
                           error = function(e) rep(0, ncol(Des)))
    Theta[[k]] <- matrix(coef, p, q)
  }
  
  # [FIX-2] alpha initialized as m x r (was n x r via nrow(Y))
  alpha_init <- if (!is.null(Z)) matrix(0, m, dim(Z)[3]) else NULL
  
  list(Theta  = Theta,
       alpha  = alpha_init,
       sigma2 = rep(max(var(as.vector(Y), na.rm = TRUE) / K, 1e-4), K),
       pi_vec = rep(1 / K, K))
}

# ==== 10. LOG-LIKELIHOOD ====================================================

#' Compute observed-data log-likelihood for the full Z + X model
#'
#' @param Y       n x m outcome matrix
#' @param X       n x m x p heterogeneous covariate array
#' @param Z       n x m x r homogeneous covariate array (or NULL)
#' @param alpha   m x r matrix of time-varying homogeneous coefficients (or NULL)
#' @param B       m x q basis
#' @param Theta   list of K  p x q matrices
#' @param sigma2  length-K variance vector
#' @param pi_vec  length-K mixing weight vector
#' @return scalar log-likelihood
#' @export
compute_loglik <- function(Y, X, Z = NULL, alpha = NULL,
                           B, Theta, sigma2, pi_vec) {
  n <- nrow(Y); m <- ncol(Y); K <- length(Theta)
  pi_mat  <- .as_pi_mat(pi_vec, K, m)            # [PAPER-2] K x m
  mu_z    <- compute_mu_hom(Z, alpha)            # n x m or NULL
  mu_list <- lapply(seq_len(K), function(k)
    compute_mu_het(Theta[[k]], B, X))             # K-list of n x m
  
  ll <- 0
  for (i in seq_len(n))
    for (t in seq_len(m)) {
      if (is.na(Y[i, t])) next
      # [FIX-5] skip cells where X is missing (het mean NA) while Y observed;
      # otherwise dnorm returns NA and the total loglik becomes NA.
      if (is.na(mu_list[[1L]][i, t])) next
      hom_it <- if (!is.null(mu_z)) mu_z[i, t] else 0
      lp <- sapply(seq_len(K), function(k)
        log(pi_mat[k, t] + 1e-12) +
          dnorm(Y[i, t],
                hom_it + mu_list[[k]][i, t],
                sqrt(sigma2[k]), log = TRUE))
      mx <- max(lp)
      ll <- ll + mx + log(sum(exp(lp - mx)))
    }
  ll
}

# ==== 11. MAIN EM LOOP ======================================================

#' Fit the Adaptive Fusion EM model with homogeneous Z and heterogeneous X
#'
#' Model:  Y_it | z_ik=1  ~  N( z_it' * alpha_t  +  x_it' * beta_t^(k),  sigma_k^2 )
#'
#' @param Y            n x m outcome matrix (NA allowed)
#' @param X            n x m x p heterogeneous covariate array (NA allowed)
#' @param Z            n x m x r homogeneous covariate array (NULL = omit)
#' @param K            number of mixture components
#' @param df_init      initial B-spline degrees of freedom
#' @param degree       spline degree
#' @param delta        E-step Epanechnikov kernel half-width (paper default 3)
#' @param lambda       ridge penalty for Theta (heterogeneous part)
#' @param lambda_f     L1 fusion penalty strength
#' @param lambda_z     ridge penalty for alpha (homogeneous part)
#' @param h            Gaussian kernel bandwidth
#' @param delta_w      fusion-weight neighborhood half-width
#' @param fuse_thr     hard fusion gap threshold
#' @param gap_thr      merge detection gap threshold (absolute; default 0.1)
#' @param w_thr        merge detection weight threshold (absolute; default 0.5)
#' @param min_duration minimum consecutive steps for merge region
#' @param tol_knot     minimum relative knot spacing
#' @param max_knots    hard cap on interior knots
#' @param rho          ADMM augmented Lagrangian parameter
#' @param max_admm     maximum ADMM iterations per component per EM step
#' @param tol_admm     ADMM convergence tolerance
#' @param max_iter     maximum EM iterations
#' @param tol          convergence tolerance on log-likelihood
#' @param verbose      print per-iteration diagnostics
#' @return list(Theta, Gamma, alpha, sigma2, pi_vec, psi, subject_group,
#'              beta_hat, group_matrix, gamma_hat, loglik, merge_info, B,
#'              time, knot_history)
#'              beta_hat is an n x m x p array of per-subject coefficients:
#'              beta_hat[i,t,] = sum_k psi[i,t,k] * Gamma[k,t,]
#'              alpha is an m x r matrix (or NULL when Z is not supplied)
#'              group_matrix is an n x m integer matrix: group_matrix[i,t] = argmax_k psi[i,t,k]
#' @export
adaptive_fusion_em <- function(
    Y,
    X,
    Z            = NULL,
    K            = 2L,
    df_init      = 6L,
    degree       = 3L,
    delta        = 3L,
    lambda       = 1e-6,
    lambda_f     = 0.1,
    lambda_z     = 1e-4,
    h            = 1.0,
    delta_w      = 3L,
    fuse_thr     = 0.05,
    gap_thr      = 0.1,
    w_thr        = 0.5,
    min_duration = 3L,
    tol_knot     = 1e-3,
    max_knots    = 30L,
    rho          = 1.0,
    max_admm     = 200L,
    tol_admm     = 1e-4,
    max_iter     = 100L,
    tol          = 1e-4,
    verbose      = TRUE
) {
  n <- nrow(Y); m <- ncol(Y); p <- dim(X)[3]
  time <- seq(0, 1, length.out = m)
  
  B      <- make_bspline_basis(m, df = df_init, degree = degree)
  init   <- init_params(Y, X, Z, B, K)
  Theta  <- init$Theta
  alpha  <- init$alpha          # NULL if Z is NULL
  sigma2 <- init$sigma2
  pi_vec <- init$pi_vec
  Gamma  <- compute_gamma(Theta, B)
  
  ll_prev      <- -Inf
  knot_history <- list()
  merge_info   <- NULL
  psi          <- NULL
  
  for (iter in seq_len(max_iter)) {
    
    # ---- E-step (residualized on Z*alpha) ----
    psi <- E_step(Y, X, Z, alpha, B, Theta, sigma2, pi_vec, delta = delta)
    
    # ---- M-step: update alpha + ADMM L1 fusion + hard snap + merge detect ----
    ms <- M_step_fusion(
      Y            = Y,
      X            = X,
      Z            = Z,
      B            = B,
      psi          = psi,
      alpha_cur    = alpha,
      sigma2_prev  = sigma2,
      Gamma_pilot  = Gamma,
      time         = time,
      lambda       = lambda,
      lambda_f     = lambda_f,
      lambda_z     = lambda_z,
      h            = h,
      delta        = delta_w,
      fuse_thr     = fuse_thr,
      gap_thr      = gap_thr,
      w_thr        = w_thr,
      min_duration = min_duration,
      rho          = rho,
      max_admm     = max_admm,
      tol_admm     = tol_admm
    )
    Theta      <- ms$Theta
    Gamma      <- ms$Gamma
    alpha      <- ms$alpha       # updated each EM iteration
    sigma2     <- ms$sigma2
    pi_vec     <- ms$pi
    merge_info <- ms$merge_info
    
    if (verbose) {
      if (!is.null(alpha))
        message(sprintf("  [iter %3d] alpha Frobenius norm = %.4f",
                        iter, sqrt(sum(alpha^2))))
      if (length(ms$fused_pairs) > 0) {
        n_fused <- sum(sapply(ms$fused_pairs, nrow))
        message(sprintf("  [iter %3d] hard-fused %d (pair, t) slots",
                        iter, n_fused))
      }
    }
    
    # ---- adaptive knot refinement ----
    if (length(merge_info$merge_segs) > 0) {
      ak <- adapt_knots(
        Gamma         = Gamma,
        merge_info    = merge_info,
        time          = time,
        B_current     = B,
        Theta_current = Theta,
        degree        = degree,
        tol_knot      = tol_knot,
        max_knots     = max_knots
      )
      if (ak$knots_added > 0) {
        B     <- ak$B_new
        Theta <- ak$Theta_new
        Gamma <- compute_gamma(Theta, B)
        knot_history[[iter]] <- list(iter        = iter,
                                     knots_added = ak$knots_added,
                                     knots       = ak$knots_new)
        if (verbose)
          message(sprintf("  [iter %3d] knots added: %d  (total interior: %d)",
                          iter, ak$knots_added, length(ak$knots_new)))
      }
    }
    
    # ---- log-likelihood and convergence check ----
    ll <- compute_loglik(Y, X, Z, alpha, B, Theta, sigma2, pi_vec)
    if (verbose)
      message(sprintf("Iter %3d | loglik = %12.4f | delta = %10.6f",
                      iter, ll, ll - ll_prev))
    
    if (ll < ll_prev - 1e-6)
      warning(sprintf(
        "Log-likelihood decreased at iter %d (%.4f -> %.4f). ",
        iter, ll_prev, ll))
    
    if (abs(ll - ll_prev) < tol) {
      ll_prev <- ll             # [FIX-4] return the final loglik, not stale
      if (verbose) message("Converged.")
      break
    }
    ll_prev <- ll
  }
  
  # ---- final E-step for consistent posteriors ----
  psi <- E_step(Y, X, Z, alpha, B, Theta, sigma2, pi_vec, delta = delta)
  
  # subject_group: global hard assignment — argmax over sum of psi across t
  subject_group <- apply(
    apply(psi, c(1, 3), sum, na.rm = TRUE),
    1, which.max
  )
  
  # group_matrix: per-(i,t) hard assignment — argmax_k psi[i,t,k]
  # Dimensions: n x m  (integer matrix, values in 1..K)
  # NA at (i,t) where psi[i,t,] is all NA (missing observations)
  group_matrix <- matrix(NA_integer_, n, m)
  for (i in seq_len(n))
    for (t in seq_len(m)) {
      psi_it <- psi[i, t, ]
      if (all(is.na(psi_it))) next
      group_matrix[i, t] <- which.max(psi_it)
    }
  
  # gamma_hat: K x m scalar summary of group trajectories.
  # Computed directly from Theta[[k]] %*% B[t,] (the B-spline parameterisation)
  # rather than from the Gamma array, to guarantee a smooth curve even when
  # hard fusion has modified Gamma pointwise during the EM.
  # For p = 1: gamma_hat[k,t] = Theta[[k]][1,] %*% B[t,]  (scalar spline value)
  # For p > 1: gamma_hat[k,t] = ||Theta[[k]] %*% B[t,]||_2
  #            The L2 norm of a smooth vector-valued B-spline curve is itself smooth.
  # beta_hat: n x m x p per-subject coefficient array.
  # Posterior-weighted mixture of the group trajectories:
  #   beta_hat[i, t, ] = sum_k psi[i, t, k] * Gamma[k, t, ]
  # With near-hard psi this equals Gamma[group_matrix[i,t], t, ].
  # NA at (i, t) where psi[i, t, ] is all NA (missing observations).
  beta_hat <- array(NA_real_, dim = c(n, m, p))
  for (t in seq_len(m)) {
    G_t <- matrix(Gamma[, t, ], nrow = K, ncol = p)   # K x p slice
    for (i in seq_len(n)) {
      psi_it <- psi[i, t, ]
      if (all(is.na(psi_it))) next
      psi_it[is.na(psi_it)] <- 0
      s_it <- sum(psi_it)
      if (s_it <= 0) next
      beta_hat[i, t, ] <- as.numeric(crossprod(psi_it / s_it, G_t))
    }
  }
  
  gamma_hat <- matrix(NA_real_, K, m)
  for (k in seq_len(K))
    for (t in seq_len(m)) {
      gvec <- as.numeric(Theta[[k]] %*% B[t, ])
      if (any(!is.finite(gvec))) next
      gamma_hat[k, t] <- if (p == 1L) gvec[1L] else sqrt(sum(gvec^2))
    }
  
  list(Theta         = Theta,
       Gamma         = Gamma,
       alpha         = alpha,          # NULL if no Z supplied
       sigma2        = sigma2,
       pi_vec        = pi_vec,
       psi           = psi,
       subject_group = subject_group,
       beta_hat      = beta_hat,       # n x m x p; psi-weighted mixture of Gamma
       group_matrix  = group_matrix,   # n x m integer; argmax_k psi[i,t,k]
       gamma_hat     = gamma_hat,
       loglik        = ll_prev,
       merge_info    = merge_info,
       B             = B,
       time          = time,
       knot_history  = knot_history)
}

# ==== Output adapter (new) ==================================================

#' Add Gamma_hat / gamma_hat_arr / beta_hat_arr to an AFEM fit.
#' beta_hat_arr broadcasts each subject's global group trajectory,
#' as the NIPS2026 version of adaptive_fusion_em() did.
#' The psi-weighted per-time estimate stays available as fit$beta_hat.
#' @param fit See source (default in usage).
#' @export
afem_standardize_output <- function(fit) {
  if (is.null(fit$Gamma)) return(fit)
  fit$Gamma_hat     <- fit$Gamma
  fit$gamma_hat_arr <- fit$Gamma
  sg <- as.integer(fit$subject_group)
  K  <- dim(fit$Gamma)[1L]
  n  <- length(sg); m <- dim(fit$Gamma)[2L]; p <- dim(fit$Gamma)[3L]
  bha <- array(NA_real_, c(n, m, p))
  for (i in seq_len(n))
    if (!is.na(sg[i]) && sg[i] >= 1L && sg[i] <= K)
      bha[i, , ] <- fit$Gamma[sg[i], , ]
  fit$beta_hat_arr <- bha
  fit
}

