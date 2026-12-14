# Collects the six case caches (written by knitting scenarios/0X_*.Rmd) into
#   scenarios/results/summary_static.csv    paper main table (exchange = 0)
#   scenarios/results/summary_all.csv       every metric x exchange x method x case
#   scenarios/results/afem_rank.csv         where AFEM is / is not best
# Run from experiment/tools/:  Rscript summarize_results.R
R <- file.path("..", "scenarios", "results")
files <- c(crossing = "01_crossing", crossing3 = "02_crossing3", merging = "03_merging",
           sequential_merging4 = "04_sequential_merging4", branching = "05_branching",
           merge_branch = "06_merge_branch")
met <- c("beta_RMSE", "beta_ratio", "gamma_RMSE", "gamma_sup", "ARI_t", "MCR",
         "MCR_near", "MCR_far", "K_acc", "K_MAE", "merge_F1", "cpu")
all <- do.call(rbind, lapply(names(files), function(cs) {
  d <- readRDS(file.path(R, paste0(files[[cs]], ".rds")))$results
  # keep, per method, only the rows of its most recent configuration
  # (the cache also keeps rows of earlier configurations)
  last_cfg <- tapply(d$config, d$method, function(x) x[length(x)])
  d <- d[d$config == last_cfg[d$method], ]
  d <- d[d$status == "ok" & grepl("metrics=v2", d$data_key), ]
  a <- aggregate(d[, met], list(method = d$method, exchange = d$exchange),
                 function(x) mean(x, na.rm = TRUE))
  a$case <- cs; a
}))
write.csv(all, file.path(R, "summary_all.csv"), row.names = FALSE)
st <- all[all$exchange == 0, ]
wide <- do.call(cbind, lapply(names(files), function(cs) {
  x <- st[st$case == cs, ]; x <- x[order(x$method), ]
  setNames(x[, met], paste(cs, met, sep = ":"))
}))
wide <- cbind(method = sort(unique(st$method)), wide)
write.csv(wide, file.path(R, "summary_static.csv"), row.names = FALSE)
rk <- do.call(rbind, lapply(split(all, list(all$case, all$exchange)), function(x) {
  do.call(rbind, lapply(c("beta_RMSE", "gamma_RMSE", "ARI_t", "MCR"), function(m) {
    hi <- m == "ARI_t"; o <- order(x[[m]], decreasing = hi)
    data.frame(case = x$case[1], exchange = x$exchange[1], metric = m,
               best = x$method[o[1]], best_value = x[[m]][o[1]],
               afem_rank = match("AFEM", x$method[o]),
               afem_value = x[[m]][x$method == "AFEM"])
  }))
}))
rk <- rk[order(rk$case, rk$metric, rk$exchange), ]
write.csv(rk, file.path(R, "afem_rank.csv"), row.names = FALSE)
cat("AFEM not best in", sum(rk$afem_rank > 1), "of", nrow(rk), "(case, exchange, metric) cells\n")
print(rk[rk$afem_rank > 1, ], digits = 3, row.names = FALSE)
