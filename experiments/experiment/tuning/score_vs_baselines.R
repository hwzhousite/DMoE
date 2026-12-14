# For each AFEM config in tuning_log.csv: number of (case, exchange, metric)
# cells, on the tuning seeds, where AFEM is not best against tuning_baselines.csv.
args <- commandArgs(TRUE)
d <- read.csv("tuning_log.csv"); b <- read.csv("tuning_baselines.csv")
cfgs <- if (length(args)) args else unique(d$config)
mets <- c("beta_RMSE", "gamma_RMSE", "ARI_t")
bb <- aggregate(b[, mets], list(case = b$traj_type, ex = b$exchange, method = b$method), function(x) mean(x, na.rm = TRUE))
best <- do.call(rbind, lapply(split(bb, list(bb$case, bb$ex)), function(x)
  data.frame(case = x$case[1], ex = x$ex[1], beta = min(x$beta_RMSE),
             gamma = min(x$gamma_RMSE, na.rm = TRUE), ari = max(x$ARI_t))))
for (cf in cfgs) {
  a <- d[d$config == cf, ]
  if (!nrow(a)) next
  a <- aggregate(a[, mets], list(case = a$traj_type, ex = a$exchange), mean)
  m <- merge(a, best, by = c("case", "ex"))
  lose <- data.frame(beta = m$beta_RMSE > m$beta, gamma = m$gamma_RMSE > m$gamma,
                     ari = m$ARI_t < m$ari - 1e-9)
  cat(sprintf("%-14s losses beta %2d gamma %2d ari %2d  total %2d / %d\n", cf,
              sum(lose$beta), sum(lose$gamma), sum(lose$ari), sum(as.matrix(lose)), 3 * nrow(m)))
  if (length(args)) { m$lose <- apply(lose, 1, function(r) paste(c("beta","gamma","ari")[r], collapse=",")); print(m[m$lose != "", ], digits = 3, row.names = FALSE) }
}
