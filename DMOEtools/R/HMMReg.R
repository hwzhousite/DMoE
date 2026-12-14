##############################################################################
#  HMMReg.R  (auto-converted from src/HMMReg.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# **New baseline** (not in `weekly/2026July5/2_baseline.R`). A K-state hidden
# Markov model of Gaussian regressions fitted with `depmixS4`
# (Visser & Speekenbrink 2010, JSS 36(7)). Each unit is one sequence; its latent
# state is the group, and the Markov chain lets units switch groups over time,
# so this is the natural baseline for the exchange-rate scenarios.

# Model: `y_it | s_it = k ~ N(phi(x_it, t)' theta_k, sigma_k^2)` with
# `phi(x, t) = x (x) B(t)` (the same B-spline features as FlexMix / MoR ST,
# `df` basis functions), and `s_i1, ..., s_im` a homogeneous Markov chain with
# K states shared by all units. The group trajectories are
# `Gamma[k, t, ] = Theta_k B(t)`; the per-period groups are the Viterbi states.

# Interface: `fit_hmm_reg(Y, X, Z, K, ...)`, same output fields as the other
# baselines. Depends on `utils_baseline.Rmd`; `load_methods("HMMReg")` loads
# both. Install with `install.packages("depmixS4")`.

# Starting values come from k-means on per-unit ridge spline coefficients
# (`n_start` k-means seeds, best log-likelihood kept) with a persistent
# transition matrix (0.95 on the diagonal).

# Incomplete (i, t) cells are dropped and the remaining periods of a unit are
# treated as consecutive.

# ==== fit_hmm_reg ===========================================================

# log-likelihood of a fitted depmix model (S4 method, works without attaching)
.hmm_ll <- function(f) as.numeric(methods::getMethod("logLik", "depmix")(f))

#' fit_hmm_reg
#'
#' See the comments above this function in the source file
#' (\code{R/HMMReg.R}) for the algorithm description.
#'
#' @param Y See source (default in usage).
#' @param X See source (default in usage).
#' @param Z See source (default in usage).
#' @param K See source (default in usage).
#' @param df See source (default in usage).
#' @param n_start See source (default in usage).
#' @param maxit See source (default in usage).
#' @param tol See source (default in usage).
#' @param seed See source (default in usage).
#' @export
fit_hmm_reg <- function(Y, X, Z = NULL, K = 2L, df = 6L,
                        n_start = 3L, maxit = 300L, tol = 1e-6,
                        seed = 1L) {
  if (!requireNamespace("depmixS4", quietly = TRUE))
    stop("fit_hmm_reg: package 'depmixS4' is required")
  n <- nrow(Y); m <- ncol(Y)
  prep <- .prep_combined(Y, X, Z)
  XZ <- prep$XZ; p_x <- prep$p_x; p <- dim(XZ)[3]

  t_seq <- seq(0, 1, length.out = m)
  B <- splines::bs(t_seq, df = df, intercept = TRUE)
  q <- ncol(B); pq <- p * q

  # .build_long_df orders rows by unit, then time -> one sequence per unit
  dl <- .build_long_df(Y, XZ, B)
  feat <- paste0("phi_", seq_len(pq))
  fmla <- stats::as.formula(paste("y ~", paste(feat, collapse = " + "), "- 1"))
  ntimes <- as.integer(table(factor(dl$subj, levels = sort(unique(dl$subj)))))

  t0 <- proc.time()[["elapsed"]]
  # Starting values: k-means on per-unit ridge spline coefficients (the
  # IC+Clust. idea), then pooled OLS per cluster; persistent transitions.
  Phi <- as.matrix(dl[, feat]); units <- sort(unique(dl$subj))
  coef_i <- t(vapply(units, function(i) {
    r <- dl$subj == i; A <- Phi[r, , drop = FALSE]
    as.numeric(solve(crossprod(A) + 1e-2 * diag(pq), crossprod(A, dl$y[r])))
  }, numeric(pq)))
  tr0 <- matrix(0.05 / max(K - 1L, 1L), K, K); diag(tr0) <- 0.95
  best <- NULL
  for (s in seq_len(n_start)) {
    set.seed(seed + s - 1L)
    km <- stats::kmeans(coef_i, centers = K, nstart = 5L)
    cl <- km$cluster[match(dl$subj, units)]
    resp0 <- unlist(lapply(seq_len(K), function(k) {
      r <- cl == k
      b <- stats::lm.fit(Phi[r, , drop = FALSE], dl$y[r])
      c(ifelse(is.na(b$coefficients), 0, b$coefficients), stats::sd(b$residuals))
    }))
    mod <- depmixS4::depmix(fmla, data = dl, nstates = K,
                            family = stats::gaussian(), ntimes = ntimes,
                            respstart = resp0, trstart = as.vector(t(tr0)),
                            instart = rep(1 / K, K))
    f <- tryCatch({
      utils::capture.output(ff <- depmixS4::fit(mod, verbose = FALSE,
                                                emcontrol = depmixS4::em.control(
                                                  maxit = maxit, tol = tol,
                                                  random.start = FALSE)))
      ff
    }, error = function(e) NULL)
    if (!is.null(f) && (is.null(best) || .hmm_ll(f) > .hmm_ll(best)))
      best <- f
  }
  t1 <- proc.time()[["elapsed"]]
  if (is.null(best)) stop("fit_hmm_reg: depmixS4 failed for all starts")

  # State-specific coefficients -> K x m x p_x trajectories
  Gamma_hat <- array(NA_real_, c(K, m, p_x))
  sigma     <- rep(NA_real_, K)
  for (k in seq_len(K)) {
    resp  <- best@response[[k]][[1]]
    coefk <- as.numeric(resp@parameters$coefficients)
    sigma[k] <- resp@parameters$sd
    Theta <- matrix(coefk[seq_len(pq)], nrow = p, ncol = q)   # same layout as .phi()
    for (tt in seq_len(m))
      Gamma_hat[k, tt, ] <- (Theta %*% B[tt, ])[seq_len(p_x)]
  }

  # Viterbi states -> n x m group matrix; subject_group = modal state
  st <- depmixS4::posterior(best, type = "viterbi")$state
  group_matrix <- matrix(NA_integer_, n, m)
  group_matrix[cbind(dl$subj, dl$tpt)] <- st
  for (i in seq_len(n)) {                       # fill gaps from neighbours
    g <- group_matrix[i, ]
    if (all(is.na(g))) { group_matrix[i, ] <- 1L; next }
    idx <- which(!is.na(g))
    prev <- pmax(findInterval(seq_len(m), idx), 1L)   # last observed period (or first)
    group_matrix[i, ] <- g[idx[prev]]
  }
  subject_group <- apply(group_matrix, 1L, function(g)
    as.integer(names(which.max(table(g)))))

  beta_hat_arr <- array(NA_real_, c(n, m, p_x))
  for (i in seq_len(n)) for (tt in seq_len(m))
    beta_hat_arr[i, tt, ] <- Gamma_hat[group_matrix[i, tt], tt, ]

  gamma_hat <- matrix(NA_real_, K, m)
  for (k in seq_len(K)) for (tt in seq_len(m))
    gamma_hat[k, tt] <- if (p_x == 1L) Gamma_hat[k, tt, 1L] else sqrt(sum(Gamma_hat[k, tt, ]^2))

  trans <- t(vapply(seq_len(K), function(k)
    as.numeric(depmixS4::getpars(best@transition[[k]])), numeric(K)))

  list(subject_group = subject_group,
       gamma_hat     = gamma_hat,
       Gamma_hat     = Gamma_hat,
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = group_matrix,
       transition    = trans,
       sigma         = sigma,
       alpha         = NULL,
       time_sec      = t1 - t0,
       fit           = best)
}

