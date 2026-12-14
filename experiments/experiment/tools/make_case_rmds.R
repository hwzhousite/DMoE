# Generates the six self-contained case files experiment/scenarios/0X_<case>.Rmd.
# Each generated Rmd holds, as plain code: the data-generating process of its
# case (copied from grid/data_simulation.Rmd), all parameters, the call and
# tuning of every method, the metrics (copied from grid/evaluation.Rmd), the
# replication loop and the result tables. Knitting one file on its own
# reproduces that case's results. Algorithms (AFEM and the baselines) come
# from the DMOE / DMOEtools packages.
#
# Run from experiment/tools/:  Rscript make_case_rmds.R
# Edit THIS file (or the source Rmds), not the generated Rmds, then regenerate.

suppressPackageStartupMessages(library(DMOEtools))

get_defs <- function(rmd, names) {
  ex <- parse(text = rmd_code(rmd), keep.source = TRUE); sr <- attr(ex, "srcref")
  out <- list()
  for (i in seq_along(ex)) {
    e <- ex[[i]]
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% names)
      out[[as.character(e[[2]])]] <- paste(as.character(sr[[i]]), collapse = "\n")
  }
  miss <- setdiff(names, names(out))
  if (length(miss)) stop("not found in ", rmd, ": ", paste(miss, collapse = ", "))
  paste(unlist(out[names]), collapse = "\n\n")
}

DS <- file.path("..", "grid", "data_simulation.Rmd")
EV <- file.path("..", "grid", "evaluation.Rmd")
dgp_common <- get_defs(DS, c("resolve_trajectory", "simulate_group_paths",
                             "inject_missing", "simulate_data"))
metrics_code <- get_defs(EV, c(".beta_slice", ".true_labels_at_t", ".collapse_traj",
                               ".build_G_ref", ".all_perms", ".ari",
                               ".effective_target_at_t", ".effective_K_trajectory",
                               ".effective_labels_at_t", "measure_beta_RMSE",
                               "measure_gamma_RMSE", "measure_ari_t",
                               "measure_K_correct", ".merge_scores",
                               "measure_gamma_sup", "fit_oracle_spline",
                               "measure_mcr_t", "measure_merge_F1"))

CASES <- list(
  list(id = "01", file = "01_crossing", traj = "crossing", K = 2L,
       title = "Case 01: two crossing trajectories (K = 2)",
       desc = "Two trajectories that swap order through a sign-reversing cosine taper on [0.30, 0.70]; they are equal only at t = 0.5.",
       windows = "data.frame(s = 0.30, e = 0.70, lab = \"cross\")"),
  list(id = "02", file = "02_crossing3", traj = "crossing3", K = 3L,
       title = "Case 02: crossing pair plus a third group (K = 3)",
       desc = "The crossing pair of Case 01 (different base) plus a third trajectory that stays below both for all t.",
       windows = "data.frame(s = 0.30, e = 0.70, lab = \"cross\")"),
  list(id = "03", file = "03_merging", traj = "merging", K = 2L,
       title = "Case 03: two trajectories merging (K = 2 to 1)",
       desc = "Two trajectories that merge over [0.35, 0.65] and are identical afterwards.",
       windows = "data.frame(s = 0.35, e = 0.65, lab = \"merge\")"),
  list(id = "04", file = "04_sequential_merging4", rmd = "04_sequential_merge", traj = "sequential_merging4", K = 4L,
       title = "Case 04: four trajectories merging in sequence (K = 4 to 1)",
       desc = "Groups 1 and 2 merge over [0.20, 0.42], groups 3 and 4 over [0.42, 0.65], and both pairs join the common base over [0.65, 0.85].",
       windows = "data.frame(s = c(0.20, 0.42, 0.65), e = c(0.42, 0.65, 0.85), lab = c(\"1+2\", \"3+4\", \"all\"))"),
  list(id = "05", file = "05_branching", traj = "branching", K = 2L,
       title = "Case 05: one trajectory branching into two (K = 1 to 2)",
       desc = "Two trajectories that are identical for t <= 0.35 and separate over [0.35, 0.65].",
       windows = "data.frame(s = 0.35, e = 0.65, lab = \"branch\")"),
  list(id = "06", file = "06_merge_branch", traj = "merge_branch", K = 2L,
       title = "Case 06: merge, stay merged, branch again (K = 2 to 1 to 2)",
       desc = "Two trajectories that merge over [0.20, 0.40], are identical (K = 1) on [0.40, 0.60], and branch apart over [0.60, 0.80] with new deviations.",
       windows = "data.frame(s = c(0.20, 0.60), e = c(0.40, 0.80), lab = c(\"merge\", \"branch\"))")
)

TEMPLATE <- readLines("case_template.Rmd", warn = FALSE)
TEMPLATE <- paste(TEMPLATE, collapse = "\n")

fill <- function(txt, key, val) gsub(paste0("@@", key, "@@"), val, txt, fixed = TRUE)

for (cs in CASES) {
  gamma_fn <- get_defs(DS, c("cosine_taper", paste0("gamma_", cs$traj)))
  txt <- TEMPLATE
  txt <- fill(txt, "TITLE", cs$title)
  txt <- fill(txt, "DESC", cs$desc)
  txt <- fill(txt, "TRAJ", cs$traj)
  txt <- fill(txt, "KTRUE", as.character(cs$K))
  txt <- fill(txt, "FILE", cs$file)
  txt <- fill(txt, "WINDOWS", cs$windows)
  txt <- fill(txt, "GAMMA_FN", gamma_fn)
  txt <- fill(txt, "DGP_COMMON", dgp_common)
  txt <- fill(txt, "METRICS", metrics_code)
  out <- file.path("..", "scenarios", paste0(if (is.null(cs$rmd)) cs$file else cs$rmd, ".Rmd"))
  writeLines(txt, out, useBytes = TRUE)
  cat("wrote", out, "\n")
}
