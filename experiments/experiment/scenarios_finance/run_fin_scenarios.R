##############################################################################
#  run_fin_scenarios.R — run the financial scenarios F1–F4
#
#  Design (default "main" grid, see FIN_DESIGNS below):
#    scenario  F1, F2, F3, F4
#    (n, m)    (100, 60), (200, 120)       units x months
#    sigma     1                           (SNR knob; "snr" design varies it)
#    noise     clean, realistic            (see FIN_NOISE in fin_dgp.R)
#    missing   none, mar 20%
#    reps      R (command line, default 20)
#  Other designs: "snr" (sigma 0.5/1/2), "missing" (all five mechanisms x
#  10/20/30%), "drift" (style-drift probability 0/0.005/0.02), "smoke" (tiny,
#  for checking the code).
#
#  Methods: AFEM + the baselines of experiment/scenarios (same tuning) +
#  GFE-TV and GFE-break (src_R/GFE.R) + Pooled (K = 1) and Oracle references.
#  Each (condition, rep) result is cached as one RDS in results/<design>/, so
#  an interrupted run restarts where it stopped.
#
#  Usage (from this folder):
#    Rscript run_fin_scenarios.R main 20            # design, reps
#    Rscript run_fin_scenarios.R smoke 1
#    Rscript run_fin_scenarios.R main 20 4          # ... on 4 cores (parallel::mclapply)
#    Rscript run_fin_scenarios.R main 20 4 "AFEM,GFE-TV,Oracle"   # subset of methods
##############################################################################

suppressPackageStartupMessages({ library(splines); library(flexmix); library(mclust); library(clue) })
args    <- commandArgs(trailingOnly = TRUE)
DESIGN  <- if (length(args) >= 1) args[1] else "main"
REPS    <- if (length(args) >= 2) as.integer(args[2]) else 20L
CORES   <- if (length(args) >= 3) as.integer(args[3]) else 1L
ONLY    <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else NULL

HERE <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(HERE, "fin_dgp.R"))) HERE <- getwd()
avail <- c("AFEM", "FlexMix", "FlexTimewise", "IndivSpline", "RegionalSpline",
           "IndivSplineFV", "RegionalSplineFV", "HetRegL1", "KernelPilot",
           "RollingWindow", "GFE")
if (requireNamespace("PAGFL", quietly = TRUE))    avail <- c(avail, "PAGFL")
if (requireNamespace("depmixS4", quietly = TRUE)) avail <- c(avail, "HMMReg")
library(DMOE); library(DMOEtools)   # DMOE = AFEM core; DMOEtools = baselines, real-data estimators, source_rmd()
source(file.path(HERE, "fin_dgp.R"))
source(file.path(HERE, "fin_metrics.R"))

# ---- designs -----------------------------------------------------------------
.grid <- function(...) expand.grid(..., stringsAsFactors = FALSE)
FIN_DESIGNS <- list(
  main    = .grid(scenario = c("F1", "F2", "F3", "F4"), nm = c("100x60", "200x120"),
                  sigma = 1, noise = c("clean", "realistic"),
                  miss_mech = c("none", "mar"), miss_prop = 0.2, switch_prob = 0),
  snr     = .grid(scenario = c("F1", "F2", "F3", "F4"), nm = "200x120",
                  sigma = c(0.5, 1, 2), noise = "realistic",
                  miss_mech = "none", miss_prop = 0, switch_prob = 0),
  missing = .grid(scenario = c("F2", "F4"), nm = "200x120", sigma = 1, noise = "realistic",
                  miss_mech = c("mcar", "mar", "mnar", "staggered", "delist"),
                  miss_prop = c(0.1, 0.2, 0.3), switch_prob = 0),
  drift   = .grid(scenario = c("F1", "F4"), nm = "200x120", sigma = 1, noise = "realistic",
                  miss_mech = "none", miss_prop = 0, switch_prob = c(0, 0.005, 0.02)),
  smoke   = .grid(scenario = c("F1", "F2", "F3", "F4"), nm = "40x30", sigma = 0.5,
                  noise = "realistic", miss_mech = "mar", miss_prop = 0.1, switch_prob = 0)
)
stopifnot(DESIGN %in% names(FIN_DESIGNS))
DES <- FIN_DESIGNS[[DESIGN]]

# ---- methods (tuning copied from experiment/scenarios/scenario_runner.Rmd) ---
AFEM_CFG <- list(df_init = 10L, lambda = 1e-4, lambda_f = 0.3, lambda_z = 1e-4, h = 1.0,
                 delta_w = 3L, fuse_thr = 0.1, min_duration = 3L, rho = 1.0,
                 max_admm = 100L, tol_admm = 1e-4, max_iter = 100L, tol = 1e-4,
                 verbose = FALSE)
if (DESIGN == "smoke") AFEM_CFG$max_iter <- 10L

fin_fitters <- function(K, m) {
  f <- list(
    `AFEM`        = function(d) do.call(adaptive_fusion_em,
                                        c(list(Y = d$Y, X = d$X, Z = d$Z, K = K), AFEM_CFG)),
    `MoR ST`      = function(d) fit_flexmix(d$Y, d$X, d$Z, K = K, df = 6L, n_start = 3L),
    `MoR TC`      = function(d) fit_flex_timewise(d$Y, d$X, d$Z, K = K),
    `IC+Clust.`   = function(d) fit_indiv_spline(d$Y, d$X, d$Z, K = K, df = 6L),
    `RIC+Clust.`  = function(d) fit_regional_spline(d$Y, d$X, d$Z, K = K, df = 6L),
    `IV+Clust.`   = function(d) fit_indiv_spline_fv(d$Y, d$X, d$Z, K = K, df = 6L),
    `RIV+Clust.`  = function(d) fit_regional_spline_fv(d$Y, d$X, d$Z, K = K, df = 6L),
    `FR ST`       = function(d) fit_het_reg_l1(d$Y, d$X, d$Z, K = K, lambda_r = 0.5),
    `KernelPilot` = function(d) fit_kernel_pilot(d$Y, d$X, d$Z, K = K, h = 0.25, lambda_r = 1e-3),
    `RollWin`     = function(d) fit_rolling_window(d$Y, d$X, d$Z, K = K,
                                                   w = max(3L, round(m / 8)), side = "centered"),
    `GFE-TV`      = function(d) fit_gfe_tv(d$Y, d$X, d$Z, K = K),
    `GFE-break`   = function(d) fit_gfe_break(d$Y, d$X, d$Z, K = K),
    `Pooled`      = function(d) fit_gfe_tv(d$Y, d$X, d$Z, K = 1L, n_start = 1L),
    `Oracle`      = function(d) fit_fin_oracle(d)
  )
  if ("PAGFL" %in% avail)    f$`PAGFL`   <- function(d) fit_pagfl(d$Y, d$X, d$Z, K = K)
  if ("HMMReg" %in% avail)  f$`HMM-Reg` <- function(d) fit_hmm_reg(d$Y, d$X, d$Z, K = K, df = 6L)
  if (!is.null(ONLY)) f <- f[intersect(names(f), ONLY)]
  f
}

# ---- one (condition, rep) ---------------------------------------------------
run_one <- function(row_id, rep) {
  cond <- DES[row_id, ]
  nm <- as.integer(strsplit(cond$nm, "x")[[1]]); n <- nm[1]; m <- nm[2]
  out_dir <- file.path(HERE, "results", DESIGN); dir.create(out_dir, FALSE, TRUE)
  key <- sprintf("%s_n%d_m%d_s%.2f_%s_%s%.2f_sw%.3f_rep%02d", cond$scenario, n, m, cond$sigma,
                 cond$noise, cond$miss_mech, cond$miss_prop, cond$switch_prob, rep)
  f_out <- file.path(out_dir, paste0(key, ".rds"))
  if (file.exists(f_out)) return(readRDS(f_out))
  seed <- 20261127L + 1000L * rep + 7L * row_id
  dat <- simulate_fin_data(cond$scenario, n = n, m = m, sigma = cond$sigma,
                           noise = cond$noise, switch_prob = cond$switch_prob,
                           miss_mech = cond$miss_mech, miss_prop = cond$miss_prop,
                           seed = seed)
  K <- dat$K
  rows <- list()
  for (meth in names(fin_fitters(K, m))) {
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch(fin_fitters(K, m)[[meth]](dat), error = function(e) e)
    cpu <- proc.time()[["elapsed"]] - t0
    met <- if (inherits(fit, "error")) NULL else
      tryCatch(fin_metrics(fit, dat, meth), error = function(e) e)
    status <- if (inherits(fit, "error")) {
      paste("fit failed:", conditionMessage(fit))
    } else if (inherits(met, "error")) {
      paste("metric failed:", conditionMessage(met))
    } else "ok"
    if (!is.list(met) || inherits(met, "error")) met <- list()
    rows[[meth]] <- data.frame(cond, n = n, m = m, rep = rep, method = meth,
                               snr = dat$snr, miss_share = dat$miss_share,
                               as.data.frame(lapply(met, function(v) if (is.null(v)) NA else v)),
                               cpu = cpu, status = status, stringsAsFactors = FALSE)
    message(sprintf("[%s rep %d] %-11s %s  beta=%.3f ARI=%.3f Kacc=%.2f (%.1fs)", key, rep, meth,
                    substr(status, 1, 30),
                    if (is.null(met$beta_RMSE)) NA else met$beta_RMSE,
                    if (is.null(met$ARI_eff)) NA else met$ARI_eff,
                    if (is.null(met$K_acc)) NA else met$K_acc, cpu))
  }
  res <- do.call(.rbind_fill, rows)
  saveRDS(res, f_out)
  res
}

.rbind_fill <- function(...) {
  L <- list(...); cols <- unique(unlist(lapply(L, names)))
  do.call(rbind, lapply(L, function(d) { for (c in setdiff(cols, names(d))) d[[c]] <- NA; d[cols] }))
}

jobs <- expand.grid(row_id = seq_len(nrow(DES)), rep = seq_len(REPS))
runner <- function(j) tryCatch(run_one(jobs$row_id[j], jobs$rep[j]),
                               error = function(e) { message("job ", j, " failed: ", conditionMessage(e)); NULL })
res_list <- if (CORES > 1L) {
  parallel::mclapply(seq_len(nrow(jobs)), runner, mc.cores = CORES)
} else lapply(seq_len(nrow(jobs)), runner)
res <- do.call(.rbind_fill, Filter(Negate(is.null), res_list))

# ---- summary ---------------------------------------------------------------------
out_dir <- file.path(HERE, "results", DESIGN)
saveRDS(res, file.path(out_dir, "ALL.rds"))
write.csv(res, file.path(out_dir, "ALL.csv"), row.names = FALSE)
ok <- res[res$status == "ok", ]
mets <- intersect(c("beta_RMSE", "gamma_RMSE", "ARI_eff", "K_acc", "ev_detect", "ev_err",
                    "switch_rate", "alpha_RMSE", "cpu"), names(ok))
by <- c("scenario", "nm", "sigma", "noise", "miss_mech", "miss_prop", "switch_prob", "method")
fmt <- function(x) sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
summ <- aggregate(ok[mets], ok[by], fmt)
fails <- aggregate(list(n_fail = res$status != "ok"), res[by], sum)
summ <- merge(summ, fails, by = by)
write.csv(summ, file.path(out_dir, "summary_mean_sd.csv"), row.names = FALSE)
cat(sprintf("\n%d fits, %d failed. Summary -> %s\n", nrow(res), sum(res$status != "ok"),
            file.path(out_dir, "summary_mean_sd.csv")))
