for (s in commandArgs(TRUE)) {
  r <- readRDS(file.path("results/strategies", paste0(s, ".rds")))
  if (s == "afem") {
    # per month: distinct group betas actually used (from beta_arr) before dropping it
    r$n_distinct_beta <- sapply(r$eval_idx, function(t) {
      b <- r$beta_arr[, t, ]; b <- b[stats::complete.cases(b), , drop = FALSE]
      nrow(unique(round(b, 12))) })
    r$beta_groups <- lapply(r$eval_idx, function(t) {
      b <- r$beta_arr[, t, ]; b <- b[stats::complete.cases(b), , drop = FALSE]; unique(b) })
  } else r$seg_mat <- NULL
  r$beta_arr <- NULL
  saveRDS(r, file.path("results/slim", paste0(s, ".rds")))
  cat(s, format(object.size(r), units = "MB"), "\n"); rm(r); invisible(gc())
}
