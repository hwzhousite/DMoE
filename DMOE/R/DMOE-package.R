#' DMOE: adaptive fusion EM
#'
#' The core method of the project. The main entry point is
#' \code{adaptive_fusion_em(Y, X, Z, K, ...)}; its building blocks
#' (\code{E_step()}, \code{M_step_fusion()}, \code{admm_l1_fusion()},
#' \code{detect_merge_regions()}, ...) are exported as well.
#' Baselines and real-data estimators are in the package 'DMOEtools'.
#'
#' @keywords internal
#' @importFrom stats dnorm quantile var
#' @importFrom splines bs
"_PACKAGE"
