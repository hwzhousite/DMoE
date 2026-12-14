# Precompute est_afem2's yearly refits in parallel (forked workers share the data).
# Each refit is saved to results/afem2_fits/fit_tXXXX.rds; the backtest in
# 04_run_strategies.Rmd (strategy afem2) then reads them instead of refitting.
# Same function, same arguments and seeds as the backtest, so results are identical.
suppressPackageStartupMessages({library(DMOE); library(DMOEtools); library(parallel)})
args  <- commandArgs(TRUE); ncores <- as.integer(args[1])
w <- readRDS("/mnt/user-data/uploads/Dec28 Empirical/crsp_wide.rds")
WIDTH <- 120L; TT <- ncol(w$Y)
t_fits <- seq(WIDTH + 1L, TT, by = 12L)
dir <- "results/afem2_fits"; dir.create(dir, showWarnings = FALSE, recursive = TRUE)
tf <- rev(t_fits)
todo <- tf[!file.exists(file.path(dir, sprintf("fit_t%04d.rds", tf)))]
cat(length(todo), "refits to do\n")
res <- mclapply(todo, function(t) {
  if (file.exists(file.path(dir, sprintf("fit_t%04d.rds", t)))) return(sprintf("t=%d skipped", t))
  tw <- seq(t - WIDTH, t - 1L)
  t0 <- proc.time()[["elapsed"]]
  r <- tryCatch(est_afem2(w$Y[, tw, drop = FALSE], w$X[, tw, , drop = FALSE], t,
                          K = 3L, N_FIT = 300L, MIN_OBS = 60L, K_AVG = 12L,
                          ASSIGN_WIN = 12L, REFIT_EVERY = 12L,
                          COMMON_INTERCEPT = TRUE, STANDARDIZE = TRUE,
                          FIT_CACHE_DIR = dir), error = function(e) conditionMessage(e))
  msg <- sprintf("t=%d %s %.0fs", t, if (is.list(r)) "ok" else paste("FAILED", r),
                 proc.time()[["elapsed"]] - t0)
  cat(msg, "\n", file = "logs/afem2_prefit_progress.log", append = TRUE)
  msg
}, mc.cores = ncores, mc.preschedule = FALSE)
print(unlist(res))
