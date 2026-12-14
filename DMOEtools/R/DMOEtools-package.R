#' DMOEtools: baselines, real-data estimators and helpers for DMOE
#'
#' Simulation baselines share the interface \code{fit_*(Y, X, Z, K, ...)}.
#' Real-data estimators share the interface
#' \code{est_*(Y_hist, X_hist, t_end, ...)} and return \code{list(beta = ...)}
#' for the backtest. \code{source_rmd()} loads the R chunks of an
#' \code{.Rmd} helper file.
#'
#' @keywords internal
#' @importFrom DMOE adaptive_fusion_em
#' @importFrom stats predict as.formula coef dist dnorm kmeans lm.fit quantile setNames smooth.spline var
#' @importFrom methods new
#' @importFrom utils modifyList
#' @importFrom splines bs
"_PACKAGE"
