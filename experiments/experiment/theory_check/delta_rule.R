# Rule of thumb of Section 5.3: delta >~ 6 sigma^2 log(n_obs K) / (c_x ||d||^2),
# evaluated on the true trajectories of the six cases. With x ~ N(1, 0.1^2 I),
# the signal of a gap d is E{(x'd)^2} = (1'd)^2 + 0.01 ||d||^2, which plays the
# role of c_x ||d||^2. For every period and every pair of groups with distinct
# trajectories we compute the gap and the delta it requires.
# Run from experiment/theory_check/: Rscript delta_rule.R
source_lines <- readLines("estep_vs_theory.R")
eval(parse(text = source_lines[1:(grep("^jobs <- expand.grid", source_lines) - 1)]))
out <- do.call(rbind, lapply(CASES, function(cs) {
  env <- load_case(cs); dat <- env$make_data(0, 1); G <- dat$G
  K <- dim(G)[1]; m <- dim(G)[2]; n_obs <- 100 * m
  r <- NULL
  for (t in seq_len(m)) for (pr in combn(K, 2, simplify = FALSE)) {
    d <- G[pr[1], t, ] - G[pr[2], t, ]
    if (sqrt(sum(d^2)) < 1e-9) next
    sig <- sum(d)^2 + 0.01 * sum(d^2)
    r <- rbind(r, data.frame(t = t, sig = sig, dstar = 6 * log(n_obs * K) / sig))
  }
  # per period: the hardest (closest) distinct pair
  h <- aggregate(dstar ~ t, r, max)
  data.frame(case = cs, K = K, med_signal = median(r$sig),
             share_ok_d1 = mean(h$dstar <= 1), share_ok_d3 = mean(h$dstar <= 3),
             share_ok_d6 = mean(h$dstar <= 6), med_dstar = median(h$dstar))
}))
print(out, digits = 3)
write.csv(out, "results/delta_rule.csv", row.names = FALSE)
