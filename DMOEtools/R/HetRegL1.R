##############################################################################
#  HetRegL1.R  (auto-converted from src/HetRegL1.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 990-1335 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("HetRegL1")` loads them in the right order.

# ==== METHOD 7: CONCAVE PAIRWISE FUSION (Ma & Huang 2015) Longitudinal adaptation for time-varying heterogeneous regression ===

#' Concave pairwise fusion ADMM for time-varying subgroup analysis.
#'
#' Direct longitudinal adaptation of Ma & Huang (2015) "A concave pairwise
#' fusion approach to subgroup analysis."
#'
#' ORIGINAL PAPER model (eq. 1):
#'   y_i = mu_i + x_i' beta + eps_i
#'   mu_i in {alpha_1,...,alpha_K}  (subject-specific intercepts, K groups)
#'   ADMM on pairwise differences eta_{ij} = mu_i - mu_j with MCP/SCAD penalty.
#'
#' OUR ADAPTATION for time-varying coefficients:
#'   Y_it = x_it' b_i(t) + z_it' alpha_t + eps_it
#'
#' Two-step algorithm:
#'
#'   Step 1. Residualise Y on Z (shared alpha_t, pooled per-time ridge).
#'
#'   Step 2. For each subject i and time t, get a pilot estimate v_i(t) via
#'     local kernel-weighted ridge regression (Shujie Ma nonparametric estimator):
#'       A_it = sum_s K_h(s,t) x_is x_is' + lambda_r I     [p x p]
#'       c_it = sum_s K_h(s,t) x_is R_is                   [p]
#'       v_i(t) = A_it^{-1} c_it
#'
#'   Step 3. At each time t, apply Ma & Huang (2015) ADMM fusion on the
#'     n pilot vectors {v_i(t)} in R^p:
#'
#'       min_{b_1,...,b_n} (1/2) sum_i ||b_i - v_i||^2
#'                         + lambda_f * sum_{i<j} p_gamma(||b_i - b_j||_2)
#'
#'     where p_gamma is MCP or SCAD applied to the L2 norm of pairwise
#'     differences (group-lasso extension of Ma & Huang eq. 3).
#'
#'     ADMM variables (following Section 3.1 of the paper):
#'       eta_{ij} = b_i - b_j  in R^p  (auxiliary; one per pair i<j)
#'       upsilon_{ij} in R^p           (dual variable)
#'
#'     Updates at each ADMM iteration:
#'
#'     (a) b-update, EXACT closed form.  The b-step FOC is
#'           (I + rho * Delta'Delta) b = v + rho * Delta'(eta - upsilon/rho)
#'         and Delta'Delta = n_v * I - 11', so by Sherman-Morrison
#'           (I + rho*Delta'Delta)^{-1} = (I + rho * 11') / (1 + rho * n_v).
#'         With w_i = v_i + rho * A_row_i,
#'           A_row_i =  sum_{j>i}(eta_{ij} - upsilon_{ij}/rho)
#'                    - sum_{j<i}(eta_{ji} - upsilon_{ji}/rho)
#'         and noting sum_i A_row_i = 0 (each pair contributes +/-), we get
#'           b_i = ( v_i + rho * A_row_i + rho * sum_j v_j ) / (1 + rho * n_v).
#'
#'     (b) eta-update (eq. 7/8/9, extended to vector norm):
#'         delta_{ij} = b_i - b_j + upsilon_{ij}/rho
#'         d = ||delta_{ij}||_2   (scalar norm of the p-vector)
#'
#'         L1:   eta_{ij} = (1 - lambda_f/(rho*d))_+ * delta_{ij}
#'               (group soft threshold)
#'
#'         MCP:  if d <= gamma*lambda_f:
#'                 eta_{ij} = (1 - lambda_f/(rho*d))_+ * delta_{ij} / (1 - 1/(gamma*rho))
#'               else:
#'                 eta_{ij} = delta_{ij}
#'
#'         SCAD: if d <= lambda_f + lambda_f/rho:
#'                 eta_{ij} = (1 - lambda_f/(rho*d))_+ * delta_{ij}
#'               elif d <= gamma*lambda_f:
#'                 eta_{ij} = (1 - gamma*lambda_f/((gamma-1)*rho*d))_+ * delta_{ij}
#'                             / (1 - 1/((gamma-1)*rho))
#'               else:
#'                 eta_{ij} = delta_{ij}
#'
#'     (c) upsilon-update:
#'         upsilon_{ij} <- upsilon_{ij} + rho*(b_i - b_j - eta_{ij})
#'
#'     Convergence: primal residual ||Delta*b - eta||_F < tol_admm.
#'
#'   Step 4. Group assignment: k-means (K supplied) on fused b_hat at each t,
#'     rolling Hungarian alignment across t; majority vote -> subject_group.
#'     The fused pairwise structure (||eta_{ij}|| < tol_fuse) is additionally
#'     summarised as a per-time diagnostic K_fuse_vec via transitive closure
#'     (union-find) of below-threshold pairs.
#'
#' @param Y         n x m  (NAs allowed)
#' @param X         n x m x p_x  heterogeneous covariates
#' @param Z         n x m x r    homogeneous covariates (NULL = omit)
#' @param K         number of groups (used for k-means post-processing)
#' @param h         kernel bandwidth on [0,1] for pilot estimate (NULL = 0.25)
#' @param lambda_r  ridge penalty for pilot kernel regression  (default 1e-3)
#' @param lambda_f  fusion penalty lambda                      (default 0.1)
#' @param penalty   one of "MCP", "SCAD", "L1"                (default "MCP")
#' @param gamma     concavity parameter for MCP/SCAD           (default 3.0)
#' @param rho       ADMM augmented Lagrangian step size        (default 1.0)
#' @param max_admm  max ADMM iterations                        (default 200)
#' @param tol_admm  ADMM primal residual convergence tolerance (default 1e-3)
#' @param tol_fuse  threshold below which ||eta_ij|| is treated as zero (default 1e-2)
#' @param lambda_z  ridge penalty for Z residualisation        (default 1e-4)
#' @param km_nstart k-means random restarts                    (default 20)
#' @param min_obs_t min observed subjects at t for clustering  (default K+1)
#' @export
fit_het_reg_l1 <- function(Y, X, Z = NULL, K = 2L,
                           h         = NULL,
                           lambda_r  = 1e-3,
                           lambda_f  = 0.1,
                           penalty   = c("MCP", "SCAD", "L1"),
                           gamma     = 3.0,
                           rho       = 1.0,
                           max_admm  = 200L,
                           tol_admm  = 1e-3,
                           tol_fuse  = 1e-2,
                           lambda_z  = 1e-4,
                           km_nstart = 20L,
                           min_obs_t = NULL) {

  penalty <- match.arg(penalty)
  n <- nrow(Y); m <- ncol(Y)
  t_global <- seq(0, 1, length.out = m)
  p_x <- dim(X)[3]
  if (is.null(min_obs_t)) min_obs_t <- K + 1L
  if (is.null(h))         h         <- 0.25

  # Concave-penalty proximal operators require these for positive denominators
  if (penalty == "MCP"  && gamma * rho <= 1)
    stop("MCP requires gamma * rho > 1")
  if (penalty == "SCAD" && (gamma - 1) * rho <= 1)
    stop("SCAD requires (gamma - 1) * rho > 1")

  t0_clock <- proc.time()["elapsed"]

  # ── Vectorised group-threshold operator ───────────────────────────────
  # Delta: n_pairs x p matrix. Returns the shrunk matrix (Ma & Huang
  # eq. 7/8/9 extended to the L2 norm of each row).
  .thresh_mat <- function(Delta, lf, rho_, gamma_, penalty_) {
    d <- sqrt(rowSums(Delta^2))
    s <- numeric(length(d))
    tiny <- d < 1e-12
    dp <- pmax(d, 1e-12)                       # safe divisor
    if (penalty_ == "L1") {
      s <- pmax(1 - lf / (rho_ * dp), 0)
    } else if (penalty_ == "MCP") {
      inside <- d <= gamma_ * lf
      s <- ifelse(inside,
                  pmax(1 - lf / (rho_ * dp), 0) / (1 - 1 / (gamma_ * rho_)),
                  1)
    } else {  # SCAD
      r1 <- d <= lf + lf / rho_
      r2 <- !r1 & d <= gamma_ * lf
      s <- rep(1, length(d))
      s[r1] <- pmax(1 - lf / (rho_ * dp[r1]), 0)
      s[r2] <- pmax(1 - gamma_ * lf / ((gamma_ - 1) * rho_ * dp[r2]), 0) /
        (1 - 1 / ((gamma_ - 1) * rho_))
    }
    s[tiny] <- 0
    Delta * s
  }

  # ── Step 1: residualise Y on Z ────────────────────────────────────────
  R     <- Y
  alpha <- NULL
  if (!is.null(Z)) {
    r_z   <- dim(Z)[3]
    alpha <- matrix(NA_real_, m, r_z)
    for (t in seq_len(m)) {
      obs_t <- which(!is.na(Y[, t]) &
                       rowSums(is.na(matrix(Z[, t, ], nrow=n, ncol=r_z))) == 0L)
      if (length(obs_t) < r_z + 1L) next
      Z_t  <- matrix(Z[obs_t, t, ], nrow=length(obs_t), ncol=r_z)
      y_t  <- Y[obs_t, t]
      a_t  <- tryCatch(
        as.numeric(solve(crossprod(Z_t) + lambda_z*diag(r_z), t(Z_t) %*% y_t)),
        error = function(e) rep(0, r_z))
      alpha[t, ]  <- a_t
      R[obs_t, t] <- y_t - as.numeric(Z_t %*% a_t)
    }
  }

  # ── Step 2: per-subject local kernel ridge pilot estimates ────────────
  # v_hat[i, t, ] = A_it^{-1} c_it  (Shujie Ma nonparametric estimator)
  pen_r <- lambda_r * diag(p_x)
  v_hat <- array(NA_real_, dim = c(n, m, p_x))

  for (i in seq_len(n)) {
    obs_i <- which(!is.na(R[i, ]) &
                     rowSums(is.na(matrix(X[i, , ], nrow=m, ncol=p_x))) == 0L)
    if (length(obs_i) < 2L) next
    x_obs <- matrix(X[i, obs_i, ], nrow=length(obs_i), ncol=p_x)
    r_obs <- R[i, obs_i]
    t_obs <- t_global[obs_i]
    for (t in seq_len(m)) {
      w    <- exp(-(t_obs - t_global[t])^2 / (2*h^2))
      if (sum(w) < 1e-10) next
      Xw   <- x_obs * w
      A_it <- crossprod(Xw, x_obs) + pen_r
      c_it <- as.numeric(t(Xw) %*% r_obs)
      v_hat[i, t, ] <- tryCatch(as.numeric(solve(A_it, c_it)),
                                error = function(e) rep(NA_real_, p_x))
    }
  }

  # ── Step 3: per-time ADMM fusion (Ma & Huang 2015, Section 3.1) ──────
  # At each t, fuse {v_i(t)} with concave pairwise penalty.
  # Denoising form: min (1/2)||b-v||^2 + lf * sum_{i<j} p_gamma(||b_i-b_j||)
  b_fused    <- array(NA_real_, dim = c(n, m, p_x))
  K_fuse_vec <- rep(NA_integer_, m)     # per-t fused-structure diagnostic

  for (t in seq_len(m)) {
    v_t   <- matrix(v_hat[, t, ], nrow=n, ncol=p_x)
    valid <- which(rowSums(is.na(v_t)) == 0L)
    n_v   <- length(valid)
    if (n_v < min_obs_t) next
    v_mat <- v_t[valid, , drop=FALSE]   # n_v x p_x

    if (n_v == 1L || lambda_f == 0) {
      b_fused[valid, t, ] <- v_mat
      K_fuse_vec[t] <- n_v
      next
    }

    # All (i < j) pairs, vectorised (column-major upper.tri gives i < j)
    iu <- which(upper.tri(diag(n_v)), arr.ind = TRUE)
    ei <- iu[, 1L]; ej <- iu[, 2L]
    n_pairs <- length(ei)
    pair_grp <- c(ei, ej)               # for rowsum() in the b-update

    # Initialise: warm-start eta at the observed pairwise differences
    # (eta = 0 would pull the first iterations toward total fusion)
    b       <- v_mat                                          # n_v x p_x
    eta     <- v_mat[ei, , drop=FALSE] - v_mat[ej, , drop=FALSE]
    upsilon <- matrix(0, nrow=n_pairs, ncol=p_x)              # dual

    sum_v <- matrix(colSums(v_mat), n_v, p_x, byrow = TRUE)
    denom <- 1 + rho * n_v

    for (iter in seq_len(max_admm)) {

      # (a) b-update: EXACT closed form (see header).  A_row via signed
      # aggregation of ZU = eta - upsilon/rho over pair endpoints; rowsum
      # returns rows in sorted group order = 1..n_v (all present).
      ZU    <- eta - upsilon / rho
      A_mat <- rowsum(rbind(ZU, -ZU), group = pair_grp)
      b     <- (v_mat + rho * A_mat + rho * sum_v) / denom

      # (b) eta-update: group threshold at delta = Delta b + upsilon/rho
      Bdiff <- b[ei, , drop=FALSE] - b[ej, , drop=FALSE]
      eta   <- .thresh_mat(Bdiff + upsilon / rho,
                           lambda_f, rho, gamma, penalty)

      # (c) dual update + primal residual
      Rmat    <- Bdiff - eta
      upsilon <- upsilon + rho * Rmat
      if (sqrt(sum(Rmat^2)) < tol_admm) break
    }

    b_fused[valid, t, ] <- b

    # Fused-structure diagnostic: number of connected components under
    # ||eta_{ij}|| < tol_fuse (union-find / transitive closure)
    d_eta  <- sqrt(rowSums(eta^2))
    parent <- seq_len(n_v)
    find_root <- function(x) { while (parent[x] != x) x <- parent[x]; x }
    for (e in which(d_eta < tol_fuse)) {
      ra <- find_root(ei[e]); rb <- find_root(ej[e])
      if (ra != rb) parent[rb] <- ra
    }
    K_fuse_vec[t] <- length(unique(vapply(seq_len(n_v), find_root, integer(1))))
  }

  # ── Step 4: extract groups ────────────────────────────────────────────
  # K-means on fused estimates (K supplied); rolling Hungarian alignment
  # across t; majority vote -> subject_group.
  time_labels <- matrix(NA_integer_, nrow=n, ncol=m)

  for (t in seq_len(m)) {
    b_t   <- matrix(b_fused[, t, ], nrow=n, ncol=p_x)
    valid <- which(rowSums(is.na(b_t)) == 0L)
    if (length(valid) < min_obs_t) next

    km_t <- tryCatch(
      kmeans(b_t[valid, , drop=FALSE],
             centers=K, nstart=km_nstart, iter.max=200L),
      error = function(e) list(cluster=rep(1L, length(valid)))
    )
    lbl_t        <- rep(NA_integer_, n)
    lbl_t[valid] <- as.integer(km_t$cluster)

    if (t == 1L || all(is.na(time_labels[, t-1L]))) {
      time_labels[, t] <- lbl_t
    } else {
      time_labels[, t] <- .align_to_ref(lbl_t, time_labels[, t-1L], K)
    }
  }

  # Fill gaps; majority vote -> subject_group
  for (i in seq_len(n)) {
    na_t    <- which(is.na(time_labels[i, ]))
    valid_t <- which(!is.na(time_labels[i, ]))
    if (length(valid_t) == 0L) { time_labels[i, ] <- 1L; next }
    for (t in na_t)
      time_labels[i, t] <- time_labels[i, valid_t[which.min(abs(valid_t - t))]]
  }

  subject_group <- .majority_vote(time_labels, K)
  group_matrix  <- time_labels
  for (i in seq_len(n))
    group_matrix[i, is.na(group_matrix[i, ])] <- subject_group[i]

  # ── Group trajectories ────────────────────────────────────────────────
  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim=c(K, m, p_x))

  for (k in seq_len(K)) {
    idx_k <- which(subject_group == k)
    if (length(idx_k) == 0L) next
    for (t in seq_len(m)) {
      b_kt <- matrix(b_fused[idx_k, t, ], nrow=length(idx_k), ncol=p_x)
      ok   <- which(rowSums(is.na(b_kt)) == 0L)
      if (length(ok) == 0L) next
      mean_b            <- colMeans(b_kt[ok, , drop=FALSE])
      gamma_hat[k, t]   <- if (p_x == 1L) mean_b[1L] else sqrt(sum(mean_b^2))
      Gamma_hat[k, t, ] <- mean_b
    }
  }

  # beta_hat_arr: the method's genuine individual-level estimate is the
  # fused b_i(t), NOT the group-mean broadcast.  NAs (times where fusion
  # was skipped) are backfilled from the assigned group's trajectory.
  beta_hat_arr <- b_fused
  for (i in seq_len(n)) {
    na_t <- which(is.na(beta_hat_arr[i, , 1L]))
    if (length(na_t) > 0L && !is.na(subject_group[i]))
      beta_hat_arr[i, na_t, ] <- Gamma_hat[subject_group[i], na_t, ]
  }

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       Gamma         = Gamma_hat,   # alias: runner / .adapt_fit expect $Gamma
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       K_fuse_vec    = K_fuse_vec,  # per-t fused-K diagnostic (tol_fuse)
       alpha         = alpha,
       b_hat         = v_hat,       # pilot (pre-fusion) estimates
       b_fused       = b_fused,     # post-fusion estimates
       time_sec      = proc.time()["elapsed"] - t0_clock)
}

