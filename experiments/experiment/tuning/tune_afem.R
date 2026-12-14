# AFEM tuning on TUNING seeds (base_seed = 9001), separate from the evaluation
# seeds used by the scenario Rmds (base_seed = 2026). Only AFEM's own tuning
# parameters are searched; the DGP and the baselines are not touched here.
#
# Uses run_scenario() from scenario_runner.Rmd (the shared runner the case
# Rmds used before 2026-12-10; same DGP, same AFEM call).
# Run from experiment/tuning/:
#   Rscript tune_afem.R <config_name> '<R list of overrides>'
# Appends one row per (scenario, exchange, rep) to tuning_log.csv.
# Tuning seeds: base_seed = 9001, 2 replications per (scenario, exchange).

args <- commandArgs(TRUE)
cfg_name  <- args[1]
overrides <- eval(parse(text = args[2]))
suppressPackageStartupMessages({ library(DMOE); library(DMOEtools); library(parallel) })
source_rmd("scenario_runner.Rmd")

SCEN <- list(crossing = 2L, crossing3 = 3L, merging = 2L,
             sequential_merging4 = 4L, branching = 2L, merge_branch = 2L)
EX   <- c(0, 0.02, 0.05, 0.10, 0.20)
REPS <- as.integer(Sys.getenv("TUNE_REPS", "2"))
jobs <- expand.grid(traj = names(SCEN), ex = EX, stringsAsFactors = FALSE)

cfg <- modifyList(SCEN_AFEM_CFG, overrides)
# Unless the overrides fix `delta`, use the chosen E-step windows:
# 3 when membership is static (exchange = 0), 1 when units switch.
BY_EX_DELTA <- Sys.getenv("TUNE_DELTA_BY_EX", "0") == "1" && is.null(overrides$delta)
res <- mclapply(seq_len(nrow(jobs)), function(i) {
  SCEN_AFEM_CFG <<- cfg
  if (BY_EX_DELTA) SCEN_AFEM_CFG$delta <<- if (jobs$ex[i] > 0)
    as.numeric(Sys.getenv("TUNE_DELTA_SWITCH", "1")) else 3L
  tr <- jobs$traj[i]
  out <- run_scenario(tr, SCEN[[tr]], jobs$ex[i], n = 100L, m = 40L, p = 3L,
                      reps = REPS, methods = "AFEM", base_seed = 9001L,
                      cache_file = NULL, verbose = FALSE)
  out$results
}, mc.cores = 4L, mc.preschedule = FALSE)
res <- do.call(rbind, res)
res$config <- cfg_name
res$overrides <- args[2]
f <- "tuning_log.csv"
write.table(res, f, sep = ",", row.names = FALSE, append = file.exists(f),
            col.names = !file.exists(f))
s <- aggregate(cbind(beta_RMSE, ARI_t, cpu) ~ ex0, transform(res, ex0 = exchange > 0), mean)
cat(cfg_name, args[2], "\n"); print(s)
