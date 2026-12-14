##############################################################################
#  plot_fin_truth.R — figure of the true group trajectories of F1–F4
#  Rows: scenarios; columns: the three coefficients (alpha, size, momentum).
#  Grey bands mark merged regimes (K_eff < K); dotted lines mark crossings.
#  Usage (from this folder):  Rscript plot_fin_truth.R   -> fin_truth.png/.pdf
##############################################################################
source("fin_dgp.R")
COLS <- c("#257de0", "#f47230", "#00b894", "#f2a600")   # fixed categorical order
draw <- function() {
  m <- 400; t <- seq(0, 1, length.out = m)
  op <- par(mfrow = c(4, 3), mar = c(2.6, 3.2, 2.2, 0.6), mgp = c(1.8, 0.5, 0),
            cex = 0.75, las = 1)
  on.exit(par(op))
  labs <- c(alpha = "group alpha", size = "size premium", mom = "momentum premium")
  for (s in names(FIN_TRAJ)) {
    G <- do.call(FIN_TRAJ[[s]], list(t = t)); K <- dim(G)[1]
    eff <- fin_effective_partition(G)
    for (j in 1:3) {
      yl <- range(G[, , j]); yl <- yl + c(-0.1, 0.1) * diff(yl)
      plot(NA, xlim = c(0, 1), ylim = yl, xlab = "t", ylab = "",
           main = sprintf("%s (%s): %s", s, FIN_DESC[[s]], labs[j]),
           cex.main = 0.8, font.main = 1, bty = "n")
      merged <- eff$K_eff < K
      if (any(merged)) {
        r <- rle(merged); e <- cumsum(r$lengths); b <- e - r$lengths + 1
        for (q in which(r$values)) rect(t[b[q]], yl[1], t[e[q]], yl[2],
                                        col = "#ececec", border = NA)
      }
      abline(h = pretty(yl), col = "#f3f3f3", lwd = 0.8)
      for (k in K:1) lines(t, G[k, , j], col = COLS[k], lwd = 2)
      if (j == 1) legend("topright", legend = paste0("k", 1:K), col = COLS[1:K],
                         lwd = 2, bty = "n", cex = 0.8, horiz = TRUE)
    }
  }
}
png("fin_truth.png", width = 1800, height = 1900, res = 170); draw(); dev.off()
pdf("fin_truth.pdf", width = 10.5, height = 11); draw(); dev.off()
cat("wrote fin_truth.png / fin_truth.pdf\n")
