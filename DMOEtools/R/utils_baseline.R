##############################################################################
#  utils_baseline.R  (auto-converted from src/utils_baseline.Rmd)
#  Generated 2026-11-27 by src_R/tools/convert_rmd_to_R.R.
#  Code is identical to the R chunks of the .Rmd; prose is kept as comments.
##############################################################################

# Shared helpers used by every baseline in `src/`: package loading, B-spline
# features, the Z + X combined-covariate strategy, and label alignment.

# Source: `weekly/2026July5/2_baseline.R`, lines 56-263 (verbatim). The file header (lines 1-55) is
# reproduced below as the description of the common interface.

# ---- (documentation chunk, eval=FALSE in the .Rmd) ----
# # ============================================================
# # baselines.R
# #
# # Baseline methods for the simulation study:
# #   "Heterogeneity-Aware Statistical Learning"
# #
# # Extended model with HOMOGENEOUS (Z) and HETEROGENEOUS (X) covariates:
# #
# #   Y_it = z_it' * alpha_t  +  x_it' * beta_t^(k)  +  epsilon_it
# #
# #   Z      : n x m x r  covariate array, SHARED time-varying coefficient
# #   X      : n x m x p  covariate array, GROUP-SPECIFIC spline coefficient
# #   alpha  : m x r matrix  — homogeneous coefficient at each time point t
# #            (same across all groups; each row alpha[t,] applies at time t)
# #
# #   When Z = NULL the model reduces to the original heterogeneous-only version.
# #
# # Strategy applied uniformly across all methods:
# #   1. Estimate alpha (m x r) via m independent per-time-point ridge regressions,
# #      each pooling all subjects observed at that time (ignoring group structure).
# #   2. Residualize: R_it = Y_it - z_it' * alpha_hat[t, ]
# #   3. Run the original heterogeneous method on R in place of Y.
# #   4. Return alpha_hat (m x r) alongside the standard output fields.
# #
# # METHOD 1 — FlexMix (mixture-of-regressions)
# #   fit_flexmix()
# #
# # METHOD 2 — Individualized Spline + coefficient k-means (bandwidth window)
# #   fit_indiv_spline()
# #
# # METHOD 3 — Regional Spline + per-region coefficient k-means
# #   fit_regional_spline()
# #
# # METHOD 4 — Individualized Spline + fitted-value k-means (bandwidth window)
# #   fit_indiv_spline_fv()
# #
# # METHOD 5 — Regional Spline + per-region fitted-value k-means
# #   fit_regional_spline_fv()
# #
# # METHOD 7 — Per-time-point heterogeneous regression (Tang et al. style)
# # METHOD 8 — Kernel Ridge Pilot + k-means (Steps 1-2 of HetRegL1, no ADMM)
# #             L1 fusion penalty solved via ADMM at each t independently;
# #             subject labels aggregated across time via majority vote.
# #   fit_het_reg_l1()
# #
# # METHOD 9 — Discrete-time FlexMix (time-wise mixture regression)
# #             At each t independently, fit a K-component mixture-of-regressions
# #             via FlexMix; align labels across time with sequential Hungarian
# #             matching on co-occurrence tables.
# #   fit_flex_timewise()
# #
# # All functions share a common interface:
# #   Input  : Y (n x m), X (n x m x p), Z (n x m x r | NULL), K, df, ...
# #   Output : list(subject_group, gamma_hat [K x m], group_matrix [n x m],
# #                 alpha [m x r] | NULL, time_sec, ...)

# ============================================================

# [pkg] removed top-level: library(splines)  (now in DESCRIPTION Imports)

# [pkg] In the package, dependencies are declared in DESCRIPTION, so this only
# checks that an (optional) package is installed instead of installing and
# attaching it at run time.
.load_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required. Install it with install.packages(\"",
         pkg, "\").", call. = FALSE)
  invisible(TRUE)
}
# [pkg] removed top-level: .load_pkg("flexmix")  (now in DESCRIPTION Imports)
# [pkg] removed top-level: .load_pkg("mclust")  (now in DESCRIPTION Imports)

# ==== SHARED INTERNAL HELPERS — BASIS AND FEATURE CONSTRUCTION ==============

# Kronecker feature: phi_it = x_it (x) b_t  (length p*q)
.phi <- function(x_it, b_t) as.numeric(outer(x_it, b_t))

# Build long-format data.frame from (residualized) Y and X.
# Rows with any NA in Y or X are dropped.
# Columns: y, phi_1 ... phi_{pq}, subj, tpt
.build_long_df <- function(Y, XZ, B) {
  # XZ is the combined covariate array (n x m x p_total)
  n <- nrow(Y); m <- ncol(Y); p <- dim(XZ)[3]; q <- ncol(B)
  feat_names <- paste0("phi_", seq_len(p * q))
  rows <- vector("list", n * m)
  idx  <- 1L
  for (i in seq_len(n))
    for (t in seq_len(m)) {
      if (is.na(Y[i, t]) || any(is.na(XZ[i, t, ]))) next
      rows[[idx]] <- c(y = Y[i, t],
                       setNames(.phi(XZ[i, t, ], B[t, ]), feat_names),
                       subj = i, tpt = t)
      idx <- idx + 1L
    }
  as.data.frame(do.call(rbind, rows[seq_len(idx - 1L)]),
                stringsAsFactors = FALSE)
}

# B-spline knot attributes fixed from a reference grid.
# Storing knots separately ensures the same spline space is used
# when evaluating at new single points (avoids basis mismatch).
.bs_knots <- function(u_ref, df) {
  b <- bs(u_ref, df = df, intercept = TRUE)
  list(knots          = attr(b, "knots"),
       boundary_knots = attr(b, "Boundary.knots"),
       degree         = attr(b, "degree"))
}

# Evaluate a B-spline at u_new using precomputed knot attributes.
.bs_eval <- function(u_new, bk) {
  bs(u_new,
     knots          = bk$knots,
     Boundary.knots = bk$boundary_knots,
     degree         = bk$degree,
     intercept      = TRUE)
}

# ==== SHARED INTERNAL HELPERS — Z + X COMBINED COVARIATE STRATEGY ===========

#
# Baseline estimation strategy: treat Z as heterogeneous
# -----------------------------------------------------------------------
# Rather than estimating a separate homogeneous alpha, we treat Z on an
# equal footing with X and concatenate them into a single (p + r)-dimensional
# heterogeneous covariate array:
#
#   XZ[i, t, ] = c( XZ[i, t, ],  Z[i, t, ] )   # length p + r
#
# Each baseline method then fits its group-specific coefficient model on
# Y and XZ with no separate Z component (Z_arg = NULL).  The group-specific
# coefficients for the first p dimensions correspond to X; the last r
# dimensions correspond to Z (treated as group-specific here).
#
# After fitting, the "alpha" field returned by each method contains the
# group-mean of the Z-column coefficients, averaged across groups weighted
# by group size.  This gives a summary comparable to the true shared alpha,
# though it is no longer constrained to be identical across groups.
#
# When Z is NULL, XZ = X and the methods reduce to the original
# heterogeneous-only version.

#' Concatenate X and Z into a single (p + r)-dimensional covariate array.
#' When Z is NULL, returns X unchanged.
#'
#' @param X  n x m x p array
#' @param Z  n x m x r array  (or NULL)
#' @return   n x m x (p + r) array  (or X when Z is NULL)
#' @noRd
.combine_ZX <- function(X, Z) {
  if (is.null(Z)) return(X)
  n <- dim(X)[1]; m <- dim(X)[2]; p <- dim(X)[3]; r <- dim(Z)[3]
  XZ <- array(NA_real_, dim = c(n, m, p + r))
  XZ[, , seq_len(p)]         <- X
  XZ[, , p + seq_len(r)]     <- Z
  XZ
}

#' Extract a group-weighted mean of the Z-column coefficients from gamma_hat.
#' gamma_hat is K x m; the last r rows of the covariate were Z.
#' Returns an m x r matrix comparable to the true alpha (or NULL if Z=NULL).
#'
#' @param gamma_hat  K x m matrix of group trajectory scalars
#'   (NOTE: this is a scalar summary; for the full coefficient extraction
#'    use the Theta matrices directly when available)
#' @param p_x      number of X covariates
#' @param r        number of Z covariates
#' @param pi_vec   length-K group proportions (for weighted average)
#' @return NULL (scalar gamma_hat does not carry per-covariate info)
#'   Full alpha extraction requires access to Theta, handled per-method.
#' @noRd
.extract_alpha_from_combined <- function(gamma_hat, p_x, r, pi_vec = NULL) {
  # gamma_hat is a scalar K x m summary (L2 norm or first component),
  # not sufficient to recover the r-dimensional alpha vector.
  # Return NULL and let calling code handle alpha separately if needed.
  NULL
}

#' Standard preamble for all baseline methods.
#' Combines X and Z, returns the combined array XZ and alpha = NULL.
#' Each method receives XZ as its covariate and Z_arg = NULL.
#'
#' @param Y        n x m outcome
#' @param X        n x m x p heterogeneous covariate
#' @param Z        n x m x r homogeneous covariate (or NULL)
#' @return list(XZ = combined n x m x (p+r) array,
#'              p_x = original X dimension,
#'              r   = Z dimension (0 if Z=NULL))
#' @noRd
.prep_combined <- function(Y, X, Z) {
  p_x <- dim(X)[3]
  r   <- if (is.null(Z)) 0L else dim(Z)[3]
  XZ  <- .combine_ZX(X, Z)
  list(XZ = XZ, p_x = p_x, r = r)
}

# ==== SHARED INTERNAL HELPERS — LABEL ALIGNMENT =============================

#' Align a set of cluster labels cur to a reference ref_col.
#' K=2: bit-flip if it improves agreement.
#' K>2: Hungarian algorithm via clue::solve_LSAP.
#' @noRd
.align_to_ref <- function(cur, ref_col, K) {
  if (K == 2L) {
    if (mean(cur == ref_col, na.rm = TRUE) <
        mean((3L - cur) == ref_col, na.rm = TRUE))
      cur <- 3L - cur
    return(cur)
  }
  .load_pkg("clue")
  tab  <- table(factor(ref_col, 1:K), factor(cur, 1:K))
  perm <- clue::solve_LSAP(max(tab) - tab)
  # [FIX 2026-11-28] solve_LSAP maps reference label r -> current label
  # perm[r]; relabelling cur needs the inverse map. perm[cur] was wrong
  # for K >= 3 (a 3-cycle relabel aligned to 0% agreement).
  match(cur, as.integer(perm))
}

#' Majority-vote aggregation across region label columns (n x n_region matrix).
#' @noRd
.majority_vote <- function(aligned_labels, K) {
  apply(aligned_labels, 1L, function(row) {
    tbl <- tabulate(row[!is.na(row)], nbins = K)
    if (all(tbl == 0L)) return(1L)
    as.integer(which.max(tbl))
  })
}

.canonicalise_components <- function(gamma_hat, subject_group,
                                     group_matrix, K) {
  #' Sort K components into a canonical ascending order by mean trajectory.
  #' Permutes gamma_hat rows and remaps subject_group / group_matrix labels
  #' so that component 1 always has the lowest mean trajectory value and
  #' component K the highest.  This makes the output deterministic regardless
  #' of the random-restart ordering inside FlexMix or k-means.
  #'
  #' @param gamma_hat     K x m matrix
  #' @param subject_group integer vector length n
  #' @param group_matrix  n x m integer matrix
  #' @param K             number of components
  #' @return list(gamma_hat, subject_group, group_matrix) — permuted
  #' @noRd
  if (is.null(gamma_hat) || all(is.na(gamma_hat)))
    return(list(gamma_hat     = gamma_hat,
                subject_group = subject_group,
                group_matrix  = group_matrix,
                perm          = seq_len(K)))

  mean_traj <- rowMeans(gamma_hat, na.rm = TRUE)
  ord       <- order(mean_traj)          # ascending by mean trajectory
  if (identical(ord, seq_len(K))) {      # already canonical — nothing to do
    return(list(gamma_hat     = gamma_hat,
                subject_group = subject_group,
                group_matrix  = group_matrix,
                perm          = seq_len(K)))
  }

  # inv_ord[k] = new label for old component k
  inv_ord <- integer(K)
  inv_ord[ord] <- seq_len(K)

  gamma_hat_new     <- gamma_hat[ord, , drop = FALSE]
  subject_group_new <- inv_ord[subject_group]
  group_matrix_new  <- matrix(inv_ord[as.integer(group_matrix)],
                              nrow = nrow(group_matrix),
                              ncol = ncol(group_matrix))

  list(gamma_hat     = gamma_hat_new,
       subject_group = as.integer(subject_group_new),
       group_matrix  = group_matrix_new,
       perm          = ord)   # ord[k] = which old component maps to new position k
}

