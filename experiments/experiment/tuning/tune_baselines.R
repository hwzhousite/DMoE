# Baselines on the TUNING seeds (base_seed = 9001, 2 reps), so AFEM can be tuned
# against the competitors without looking at the evaluation seeds.
# Run from experiment/tuning/:  Rscript tune_baselines.R
suppressPackageStartupMessages({ library(DMOE); library(DMOEtools); library(parallel) })
source_rmd("scenario_runner.Rmd")
SCEN <- list(crossing = 2L, crossing3 = 3L, merging = 2L,
             sequential_merging4 = 4L, branching = 2L, merge_branch = 2L)
jobs <- expand.grid(traj = names(SCEN), ex = c(0, 0.02, 0.05, 0.10, 0.20),
                    stringsAsFactors = FALSE)
BASE_M <- c("HMM-Reg", "MoR ST", "RIC+Clust.", "RIV+Clust.", "FR ST", "MoR TC")
res <- do.call(rbind, mclapply(seq_len(nrow(jobs)), function(i) {
  run_scenario(jobs$traj[i], SCEN[[jobs$traj[i]]], jobs$ex[i], n = 100L, m = 40L,
               p = 3L, reps = 2L, methods = BASE_M, base_seed = 9001L,
               cache_file = NULL, verbose = FALSE)$results
}, mc.cores = 4L, mc.preschedule = FALSE))
write.csv(res, "tuning_baselines.csv", row.names = FALSE)
