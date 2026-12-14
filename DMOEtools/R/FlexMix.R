##############################################################################
#  FlexMix.R  (auto-converted from src/FlexMix.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Source: `weekly/2026July5/2_baseline.R`, lines 264-395 (verbatim). Depends on `utils_baseline.Rmd`;
# `load_methods("FlexMix")` loads them in the right order.

# ==== METHOD 1: FLEXMIX =====================================================

#' Fit FlexMix mixture-of-regressions with optional homogeneous Z.
#'
#' When Z is supplied:
#'   1. alpha estimated via pooled ridge-WLS on Z.
#'   2. FlexMix fitted on residual R = Y - Z * alpha_hat.
#'   3. alpha_hat returned in output list.
#'
#' @param Y          n x m outcome matrix  (NAs allowed)
#' @param X          n x m x p heterogeneous covariate array  (NAs allowed)
#' @param Z          n x m x r homogeneous covariate array (NULL = omit)
#' @param K          number of mixture components
#' @param df         B-spline degrees of freedom for time
#' @param lambda_z   ridge penalty for alpha  (default 1e-4)
#' @param iter_max   max EM iterations
#' @param n_start    random restarts (uses stepFlexmix when > 1)
#' @param min_prior  component pruning threshold
#'
#' @return list(subject_group, gamma_hat [K x m], group_matrix [n x m],
#'              alpha [r] | NULL, time_sec, fit)
#' @export
fit_flexmix <- function(Y, X, Z = NULL, K = 2L, df = 6L,
                        lambda_z  = 1e-4,
                        iter_max  = 200L,
                        n_start   = 3L,
                        min_prior = 0.05) {

  n <- nrow(Y); m <- ncol(Y)

  # Combined XZ covariate
  prep  <- .prep_combined(Y, X, Z)
  XZ    <- prep$XZ        # combined (p + r)-dim covariate
  p_x   <- prep$p_x       # original X columns (1..p_x)
  p     <- dim(XZ)[3]     # total covariate dim = p_x + r
  alpha <- NULL            # Z treated heterogeneously; no shared alpha

  # Global B-spline basis on [0,1]
  t_seq <- seq(0, 1, length.out = m)
  B     <- bs(t_seq, df = df, intercept = TRUE)
  q     <- ncol(B);  pq <- p * q

  df_long    <- .build_long_df(Y, XZ, B)
  feat_names <- paste0("phi_", seq_len(pq))
  fmla       <- as.formula(
    paste("y ~", paste(feat_names, collapse = " + "), "- 1")
  )

  na_result <- list(subject_group = rep(1L, n),
                    gamma_hat     = matrix(NA_real_, K, m),
                    group_matrix  = matrix(1L, n, m),
                    alpha         = alpha,
                    time_sec      = NA_real_,
                    fit           = NULL)

  if (nrow(df_long) < K * (pq + 1L)) {
    warning("fit_flexmix: insufficient observations after NA removal.")
    return(na_result)
  }

  fm_ctrl <- list(iter.max  = iter_max,
                  minprior  = min_prior,
                  tolerance = 1e-5)

  t0  <- proc.time()["elapsed"]
  fit <- tryCatch({
    if (n_start > 1L)
      flexmix::stepFlexmix(fmla, data = df_long, k = K,
                           nrep = n_start, control = fm_ctrl)
    else
      flexmix::flexmix(fmla, data = df_long, k = K, control = fm_ctrl)
  }, error = function(e) {
    warning(sprintf("fit_flexmix: flexmix error \u2014 %s", conditionMessage(e)))
    NULL
  })
  t1 <- proc.time()["elapsed"]

  if (is.null(fit)) return(modifyList(na_result, list(time_sec = t1 - t0)))
  if (inherits(fit, "stepFlexmix")) fit <- flexmix::getModel(fit, "BIC")

  # Subject-level group assignment (majority vote over time points)
  cls_long          <- flexmix::clusters(fit)
  df_long$cls       <- cls_long
  subj_tbl          <- tapply(df_long$cls, df_long$subj,
                              function(x) as.integer(names(which.max(table(x)))))
  subject_group     <- rep(1L, n)
  valid_subj        <- as.integer(names(subj_tbl))
  subject_group[valid_subj] <- as.integer(subj_tbl)

  # group_matrix: FlexMix gives subject-level (time-invariant) labels
  group_matrix <- matrix(subject_group, nrow = n, ncol = m)

  # gamma_hat from fitted regression coefficients
  params    <- flexmix::parameters(fit)
  gamma_hat    <- matrix(NA_real_, K, m)
  Gamma_hat <- array(NA_real_, dim = c(K, m, p_x))  # K x m x p_x estimated group trajectories

  for (k in seq_len(K)) {
    raw    <- if (is.list(params)) as.numeric(params[[k]]) else
      as.numeric(params[, k])
    coef_k <- raw[seq_len(min(pq, length(raw)))]
    if (length(coef_k) < pq) {
      warning(sprintf("fit_flexmix: component %d got %d coefs, expected %d",
                      k, length(coef_k), pq))
      next
    }
    Theta_k  <- matrix(coef_k, nrow = p, ncol = q, byrow = FALSE)
    Theta_kx <- Theta_k[seq_len(p_x), , drop = FALSE]  # X-block only
    for (t in seq_len(m)) {
      gvec            <- as.numeric(Theta_kx %*% B[t, ])   # p_x-vector
      gamma_hat[k, t]      <- if (p_x == 1L) gvec[1L] else sqrt(sum(gvec^2))
      Gamma_hat[k, t, ] <- gvec
    }
  }

  # Canonicalise component ordering: sort by ascending mean trajectory
  can <- .canonicalise_components(gamma_hat, subject_group, group_matrix, K)
  Gamma_hat <- Gamma_hat[can$perm, , , drop = FALSE]
  # Broadcast K x m x p -> n x m x p
  beta_hat_arr <- Gamma_hat[can$subject_group, , , drop = FALSE]

  list(subject_group = can$subject_group,
       gamma_hat     = can$gamma_hat,
       Gamma_hat     = Gamma_hat,          # K x m x p_x estimated group trajectories
       beta_hat_arr  = beta_hat_arr,
       group_matrix  = can$group_matrix,
       alpha         = alpha,
       time_sec      = t1 - t0,
       fit           = fit)
}

