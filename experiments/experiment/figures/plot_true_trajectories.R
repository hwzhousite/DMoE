# Plot the true group trajectories beta_k(t) of the six simulation scenarios
# (experiment/scenarios/01-06). The curves come straight from simulate_data()
# in experiment/grid/data_simulation.Rmd, so the figure always matches the code.
#
# Run from experiment/figures/:   Rscript plot_true_trajectories.R
# Output (this folder):
#   true_trajectories.pdf / .png        scalar curve, coordinate j = 1 (paper figure)
#   true_trajectories_all_p.pdf / .png  all p = 3 coordinates (beta_kj = sqrt(j) * beta_k1)

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

# --- load the data-generating code ------------------------------------------
# source_rmd() is the DMOEtools helper; it is sourced from the package source
# so this script runs without installing DMOE / DMOEtools.
if (!exists("source_rmd")) source(file.path("..", "..", "DMOEtools", "R", "source_rmd.R"))
source_rmd(file.path("..", "grid", "data_simulation.Rmd"))

# --- scenarios (same traj_type / K as scenarios/01-06_*.Rmd) ------------------
SCEN <- data.frame(
  id    = c("01", "02", "03", "04", "05", "06"),
  traj  = c("crossing", "crossing3", "merging", "sequential_merging4", "branching",
            "merge_branch"),
  K     = c(2L, 3L, 2L, 4L, 2L, 2L),
  title = c("(a) Crossing, K = 2", "(b) Crossing with a third group, K = 3",
            "(c) Merging, K = 2 to 1", "(d) Sequential merging, K = 4 to 1",
            "(e) Branching, K = 1 to 2",
            "(f) Merge then branch, K = 2 to 1 to 2"),
  stringsAsFactors = FALSE)

# Taper windows (start, end, label) as hard-coded in the gamma_* functions.
WINDOWS <- list(
  crossing            = data.frame(s = 0.30, e = 0.70, lab = "cross"),
  crossing3           = data.frame(s = 0.30, e = 0.70, lab = "cross"),
  merging             = data.frame(s = 0.35, e = 0.65, lab = "merge"),
  sequential_merging4 = data.frame(s = c(0.20, 0.42, 0.65), e = c(0.42, 0.65, 0.85),
                                   lab = c("1+2", "3+4", "all")),
  branching           = data.frame(s = 0.35, e = 0.65, lab = "branch"),
  merge_branch        = data.frame(s = c(0.20, 0.60), e = c(0.40, 0.80),
                                   lab = c("merge", "branch")))

M_DESIGN <- 40L   # m used in the scenarios (design points shown as dots)
P        <- 3L
T_FINE   <- seq(0, 1, length.out = 401)

# G[k, t, j] from simulate_data(); n, seed and X do not affect G.
true_G <- function(traj, K, t_seq)
  simulate_data(n = 1L, K = K, p = P, traj_type = traj, t_seq = t_seq, seed = 1L)$G

long_df <- function(G, t_seq, j) {
  K <- dim(G)[1]
  data.frame(t = rep(t_seq, each = K), value = as.vector(G[, , j]),
             group = factor(rep(seq_len(K), times = length(t_seq))), j = j)
}

# Okabe-Ito, colour-blind safe
PAL <- c(`1` = "#E69F00", `2` = "#0072B2", `3` = "#009E73", `4` = "#CC79A7")

panel <- function(s, coords = 1L) {
  Gf <- true_G(s$traj, s$K, T_FINE)
  Gd <- true_G(s$traj, s$K, seq(0, 1, length.out = M_DESIGN))
  fine <- do.call(rbind, lapply(coords, function(j) long_df(Gf, T_FINE, j)))
  des  <- do.call(rbind, lapply(coords, function(j)
            long_df(Gd, seq(0, 1, length.out = M_DESIGN), j)))
  w    <- WINDOWS[[s$traj]]
  w$shade <- rep(c("grey85", "grey93"), length.out = nrow(w))  # alternate adjacent windows
  ytop <- max(fine$value); yr <- diff(range(fine$value))
  g <- ggplot() +
    geom_rect(data = w, aes(xmin = s, xmax = e, ymin = -Inf, ymax = Inf, fill = shade),
              alpha = 0.7, inherit.aes = FALSE) +
    scale_fill_identity() +
    geom_text(data = w, aes(x = (s + e) / 2, y = ytop + 0.10 * yr, label = lab),
              size = 2.6, colour = "grey30") +
    geom_line(data = fine, aes(t, value, colour = group), linewidth = 0.8) +
    geom_point(data = des, aes(t, value, colour = group), size = 0.7) +
    scale_colour_manual(values = PAL, name = "group k",
                        limits = names(PAL), drop = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.2), expand = expansion(mult = 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.10))) +
    labs(title = s$title, x = expression(t), y = expression(beta[k](t))) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(size = 9, face = "bold"))
  if (length(coords) > 1L)
    g <- g + facet_wrap(~ j, nrow = 1, scales = "free_y",
                        labeller = labeller(j = function(x) paste0("j = ", x))) +
             labs(y = expression(beta[kj](t)))
  g
}

save_both <- function(p, stem, w, h) {
  ggsave(paste0(stem, ".pdf"), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

rows <- split(SCEN, seq_len(nrow(SCEN)))

# Main figure: coordinate j = 1, 3 + 2 panels.
# Curves: coordinate j = 1 of simulate_data()$G; dots: the m = 40 design points;
# shaded: taper windows.
main <- wrap_plots(lapply(rows, panel), ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
save_both(main, "true_trajectories", w = 9, h = 6)

# All p = 3 coordinates, one row per scenario.
allp <- wrap_plots(lapply(rows, panel, coords = seq_len(P)), ncol = 1, guides = "collect") &
  theme(legend.position = "bottom")
save_both(allp, "true_trajectories_all_p", w = 9, h = 14)

# Sanity checks against the design: exact equality where tapers are 0/1.
chk <- function(traj, K, cond) { G <- true_G(traj, K, T_FINE)[, , 1]; cond(G) }
stopifnot(
  chk("merging", 2L, function(G) all(abs(G[1, T_FINE >= 0.65] - G[2, T_FINE >= 0.65]) < 1e-12)),
  chk("branching", 2L, function(G) all(abs(G[1, T_FINE <= 0.35] - G[2, T_FINE <= 0.35]) < 1e-12)),
  chk("sequential_merging4", 4L, function(G)
    all(abs(G[1, T_FINE >= 0.42] - G[2, T_FINE >= 0.42]) < 1e-12) &&
    all(abs(G[3, T_FINE >= 0.65] - G[4, T_FINE >= 0.65]) < 1e-12) &&
    all(abs(G[1, T_FINE >= 0.85] - G[4, T_FINE >= 0.85]) < 1e-12)),
  chk("merge_branch", 2L, function(G) {
    mid <- T_FINE >= 0.40 & T_FINE <= 0.60
    all(abs(G[1, mid] - G[2, mid]) < 1e-12) && all(G[1, !mid] > G[2, !mid]) }),
  chk("crossing", 2L, function(G) abs(G[1, 201] - G[2, 201]) < 1e-12))
message("Saved true_trajectories{,_all_p}.{pdf,png}; design checks passed.")
