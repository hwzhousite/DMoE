##############################################################################
#  RollingWindow.R  (auto-converted from src/RollingWindow.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 1778-end (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("RollingWindow")` loads them in the right order.

# ==== METHOD 9: ROLLING WINDOW ESTIMATION Local-constant windowed regression for time-varying heterogeneous coefficients ===

#' Rolling-window estimation of individual and group coefficient trajectories.
#'
#' Model:  Y_it = x_it' b_i(t) + z_it' alpha_t + eps_it
#'
#' Local-constant approximation: within a window W(t) of time points around t,
#' coefficients are treated as constant.  This is the boxcar-kernel analogue
#' of the local kernel pilot (KernelPilot), and the simplest honest
#' time-varying baseline.
#'
#' Algorithm, for each t = 1..m:
#'
#'   Step 0. Residualise Y on Z per time point (pooled per-time ridge),
#'     identical to the other baselines: R_it = Y_it - z_it' alpha_hat_t.
#'
#'   Step 1. INDIVIDUAL estimate (beta): per-subject ridge on the subject's
#'     observations pooled over W(t):
#'       b_i(t) = ( sum_{s in W(t)} x_is x_is' + lambda_r I )^{-1}
#'                  sum_{s in W(t)} x_is R_is
#'
#'   Step 2. GROUPING: k-means (K supplied) on { b_i(t) } at each t,
#'     rolling Hungarian alignment across t; majority vote -> subject_group.
#'
#'   Step 3. GROUP estimate (gamma): pooled within-group ridge over W(t),
#'     using all observations of subjects assigned to group k:
#'       gamma_k(t) = ( sum_{i in G_k} sum_{s in W(t)} x_is x_is' + lambda_r I )^{-1}
#'                      sum_{i in G_k} sum_{s in W(t)} x_is R_is
#'     Pooling gives gamma the full sqrt(n_k * |W|) variance reduction;
#'     beta stays genuinely individual-level (Step 1), consistent with the
#'     convention used for the concave-fusion baseline.
#'
#' Window definition (indices, inclusive):
#'   side = "centered":  W(t) = [t - w, t + w]   (clipped to [1, m])
#'   side = "trailing":  W(t) = [t - w + 1, t]   (clipped; strict
#'                        no-lookahead -- use this for the CRSP protocol)
#'
#' @param Y         n x m  (NAs allowed)
#' @param X         n x m x p_x  heterogeneous covariates
#' @param Z         n x m x r    homogeneous covariates (NULL = omit)
#' @param K         number of groups (k-means)
#' @param w         window half-width (centered) or full width (trailing),
#'                  in time-point units (default: max(3, round(m/8)))
#' @param side      "centered" or "trailing"                  (default centered)
#' @param lambda_r  ridge penalty for windowed regressions    (default 1e-3)
#' @param lambda_z  ridge penalty for Z residualisation       (default 1e-4)
#' @param km_nstart k-means random restarts                   (default 20)
#' @param min_obs_i min obs per subject in window to fit b_i  (default p_x + 1)
#' @param min_obs_t min subjects with valid b_i at t to cluster (default K + 1)
#' @export
fit_rolling_window <- function(Y, X, Z = NULL, K = 2L,
                               w         = NULL,
                               side      = c("centered", "trailing"),
                               lambda_r  = 1e-3,
                               lambda_z  = 1e-4,
                               km_nstart = 20L,
                               min_obs_i = NULL,
                               min_obs_t = NULL) {

  side <- match.arg(side)
  n <- nrow(Y); m <- ncol(Y)
  p_x <- dim(X)[3]
  if (is.null(w))         w         <- max(3L, round(m / 8))
  if (is.null(min_obs_i)) min_obs_i <- p_x + 1L
  if (is.null(min_obs_t)) min_obs_t <- K + 1L

  t0_clock <- proc.time()["elapsed"]
  pen_r <- lambda_r * diag(p_x)

  # Window index sets, precomputed once
  win_idx <- lapply(seq_len(m), function(t) {
    if (side == "centered") seq(max(1L, t - w), min(m, t + w))
    else                    seq(max(1L, t - w + 1L), t)
  })

  # ── Step 0: residualise Y on Z (per-time pooled ridge) ────────────────
  R     <- Y
  alpha <- NULL
  if (!is.null(Z)) {
    r_z   <- dim(Z)[3]
    alpha <- matrix(NA_real_, m, r_z)
    for (t in seq_len(m)) {
      obs_t <- which(!is.na(Y[, t]) &
                       rowSums(is.na(matrix(Z[, t, ], nrow=n, ncol=r_z))) == 0L)
      if (length(obs_t) < r_z + 1L) next
      Z_t <- matrix(Z[obs_t, t, ], nrow=length(obs_t), ncol=r_z)
      y_t <- Y[obs_t, t]
      a_t <- tryCatch(
        as.numeric(solve(crossprod(Z_t) + lambda_z*diag(r_z), t(Z_t) %*% y_t)),
        error = function(e) rep(0, r_z))
      alpha[t, ]  <- a_t
      R[obs_t, t] <- y_t - as.numeric(Z_t %*% a_t)
    }
  }

  # ── Step 1: per-subject rolling-window ridge -> beta_hat_arr ─────────
  beta_hat_arr <- array(NA_real_, dim = c(n, m, p_x))

  for (i in seq_len(n)) {
    X_i   <- matrix(X[i, , ], nrow = m, ncol = p_x)
    ok_i  <- which(!is.na(R[i, ]) & rowSums(is.na(X_i)) == 0L)
    if (length(ok_i) < min_obs_i) next
    for (t in seq_len(m)) {
      s <- intersect(win_idx[[t]], ok_i)
      if (length(s) < min_obs_i) next
      X_w <- X_i[s, , drop = FALSE]
      r_w <- R[i, s]
      beta_hat_arr[i, t, ] <- tryCatch(
        as.numeric(solve(crossprod(X_w) + pen_r, crossprod(X_w, r_w))),
        error = function(e) rep(NA_real_, p_x))
    }
  }

  # ── Step 2: per-time clustering + rolling alignment ───────────────────
  time_labels <- matrix(NA_integer_, nrow = n, ncol = m)

  for (t in seq_len(m)) {
    b_t   <- matrix(beta_hat_arr[, t, ], nrow = n, ncol = p_x)
    valid <- which(rowSums(is.na(b_t)) == 0L)
    if (length(valid) < min_obs_t) next

    km_t <- tryCatch(
      kmeans(b_t[valid, , drop = FALSE],
             centers = K, nstart = km_nstart, iter.max = 200L),
      error = function(e) list(cluster = rep(1L, length(valid)))
    )
    lbl_t        <- rep(NA_integer_, n)
    lbl_t[valid] <- as.integer(km_t$cluster)

    if (t == 1L || all(is.na(time_labels[, t-1L]))) {
      time_labels[, t] <- lbl_t
    } else {
      time_labels[, t] <- .align_to_ref(lbl_t, time_labels[, t-1L], K)
    }
  }

  # Fill gaps.  Centered: nearest valid label (either direction).
  # Trailing (causal): most recent PAST label only -- filling from the
  # future would leak information into the backtest.
  for (i in seq_len(n)) {
    na_t    <- which(is.na(time_labels[i, ]))
    valid_t <- which(!is.na(time_labels[i, ]))
    if (length(valid_t) == 0L) { time_labels[i, ] <- 1L; next }
    for (t in na_t) {
      if (side == "trailing") {
        past <- valid_t[valid_t < t]
        time_labels[i, t] <- if (length(past) > 0L) time_labels[i, max(past)]
        else time_labels[i, min(valid_t)]  # burn-in only
      } else {
        time_labels[i, t] <- time_labels[i, valid_t[which.min(abs(valid_t - t))]]
      }
    }
  }

  subject_group <- .majority_vote(time_labels, K)   # full-sample summary label
  group_matrix  <- time_labels

  # Per-t group composition used for the pooled gamma step and backfill:
  #   centered: static full-sample majority label (standard convention)
  #   trailing: RUNNING majority vote over labels[1:t] (causal)
  grp_at_t <- matrix(NA_integer_, n, m)
  if (side == "trailing") {
    for (i in seq_len(n)) {
      cnt <- integer(K)
      for (t in seq_len(m)) {
        l <- time_labels[i, t]
        if (!is.na(l)) cnt[l] <- cnt[l] + 1L
        grp_at_t[i, t] <- if (sum(cnt) == 0L) NA_integer_ else which.max(cnt)
      }
    }
  } else {
    grp_at_t[] <- subject_group
  }

  # ── Step 3: pooled within-group rolling-window ridge -> Gamma ────────
  gamma_hat <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))

  for (k in seq_len(K)) {
    for (t in seq_len(m)) {
      idx_k <- which(grp_at_t[, t] == k)
      if (length(idx_k) == 0L) next
      s_win <- win_idx[[t]]
      # stack all (i in G_k, s in W(t)) observations
      XtX <- matrix(0, p_x, p_x); Xty <- numeric(p_x); n_obs <- 0L
      for (i in idx_k) {
        X_i <- matrix(X[i, s_win, ], nrow = length(s_win), ncol = p_x)
        r_i <- R[i, s_win]
        ok  <- which(!is.na(r_i) & rowSums(is.na(X_i)) == 0L)
        if (length(ok) == 0L) next
        Xo  <- X_i[ok, , drop = FALSE]
        XtX <- XtX + crossprod(Xo)
        Xty <- Xty + as.numeric(crossprod(Xo, r_i[ok]))
        n_obs <- n_obs + length(ok)
      }
      if (n_obs < p_x + 1L) next
      g_kt <- tryCatch(as.numeric(solve(XtX + pen_r, Xty)),
                       error = function(e) rep(NA_real_, p_x))
      Gamma_hat[k, t, ] <- g_kt
      gamma_hat[k, t]   <- if (p_x == 1L) g_kt[1L] else sqrt(sum(g_kt^2))
    }
  }

  # Backfill beta NAs (subjects/times where the individual window was too
  # thin) from the per-t assigned group's pooled trajectory.  In trailing
  # mode grp_at_t is the running (causal) label, so backfilled values also
  # respect no-lookahead.
  for (i in seq_len(n)) {
    na_t <- which(is.na(beta_hat_arr[i, , 1L]))
    for (t in na_t) {
      g <- grp_at_t[i, t]
      if (!is.na(g)) beta_hat_arr[i, t, ] <- Gamma_hat[g, t, ]
    }
  }

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       Gamma         = Gamma_hat,   # alias: runner / .adapt_fit expect $Gamma
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       alpha         = alpha,
       w             = w,
       side          = side,
       time_sec      = proc.time()["elapsed"] - t0_clock)
}

