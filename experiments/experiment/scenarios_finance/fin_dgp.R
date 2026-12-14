##############################################################################
#  fin_dgp.R — financial-market style data-generating processes (F1 – F4)
#
#  Model (paper eq. model / subgroup):
#     Y_it = z_it' alpha_t + x_it' beta_it + e_it,
#     beta_it = gamma_{g_it}(t),   g_it in {1..K}
#
#  Financial reading (monthly panel of stocks / characteristic portfolios):
#     Y_it   : excess return of unit i in month t (scaled units)
#     x_it   : (1, SIZE_it, MOM_it)   — intercept + two standardized,
#              persistent firm characteristics
#     gamma_k(t) = (group alpha, size premium, momentum premium) of group k
#     z_it   : (VALUE_it, LIQ_it) — controls whose premia alpha_t are shared
#              by all groups (homogeneous part)
#
#  Common market backbone mu(t) (shared by every group, so it never creates
#  or destroys structure): business cycle + crisis draw-down + momentum crash.
#  Group structure is written as  gamma_k(t) = mu(t) + D_k(t)  where D_k is
#  built from cosine tapers, so merged groups are EXACTLY equal (0 * x = 0).
#
#  Scenarios
#    F1  style rotation       K = 2   crossing (single or double)       K_eff 2
#    F2  integration / frag.  K = 3   merge -> branch                   3 -> 2 -> 3
#    F3  disruption           K = 3   sequential branching              1 -> 2 -> 3
#    F4  crisis full cycle    K = 4   cross + merge (3 into 1) + branch 4 -> 2 -> 4
#                                     with label re-ordering through the merge
#
#  Realistic noise layer (each switchable): group-specific sigma_k, crisis
#  volatility spike, GARCH(1,1), Student-t errors, an omitted common factor
#  (cross-sectional dependence), persistent and correlated characteristics,
#  sticky Markov style drift (membership switching), and five missing-data
#  mechanisms incl. MAR (size-driven) and MNAR (return-driven / delisting).
#
#  Everything is base R + splines. Main entry point: simulate_fin_data().
##############################################################################

# ---- 0. smooth building blocks ----------------------------------------------
fin_ct   <- function(t, a, b)                       # 1 -> 0 on [a, b], exact outside
  ifelse(t <= a, 1, ifelse(t >= b, 0, 0.5 * (1 + cos(pi * (t - a) / (b - a)))))
fin_up   <- function(t, a, b) 1 - fin_ct(t, a, b)   # 0 -> 1 on [a, b]
fin_bump <- function(t, c, w) exp(-0.5 * ((t - c) / w)^2)

# outer product helper: scalar path (length m) times direction (length p) -> m x p
.sp <- function(s, u) outer(as.numeric(s), as.numeric(u))

# ---- 1. common market backbone mu(t)  (m x 3) --------------------------------
#   col 1  market-level expected excess return: 6-7 year business cycle and a
#          crisis draw-down centred at tau_c
#   col 2  size premium: slow cycle, mildly negative on average
#   col 3  momentum premium: positive on average, crashes in the rebound just
#          after the crisis (tau_c + 0.06), as in 2009
fin_market_backbone <- function(t, tau_c = 0.45, crash = 1) {
  cbind(
    0.60 + 0.35 * sin(2 * pi * 1.5 * t + 0.3) - 1.00 * crash * fin_bump(t, tau_c, 0.045),
   -0.25 + 0.20 * cos(2 * pi * t + 0.5),
    0.90 + 0.25 * sin(2 * pi * 2 * t)       - 1.60 * crash * fin_bump(t, tau_c + 0.06, 0.04)
  )
}

# ---- 2. scenario trajectories: return K x m x 3 array -----------------------
.to_array <- function(lst) {               # list of K (m x p) matrices -> K x m x p
  K <- length(lst); m <- nrow(lst[[1]]); p <- ncol(lst[[1]])
  G <- array(NA_real_, c(K, m, p))
  for (k in seq_len(K)) G[k, , ] <- lst[[k]]
  dimnames(G) <- list(paste0("k", seq_len(K)), NULL, c("alpha", "size", "mom"))
  G
}

# F1: style rotation (value-tilted vs growth-tilted), transversal crossing(s).
#     n_cross = 1: one rotation at 0.45; n_cross = 2: rotations at 0.35, 0.75.
#     Both groups equal mu(t) only at the crossing instants -> K_eff = 2.
fin_traj_F1 <- function(t, n_cross = 1L, amp = 1.0) {
  mu <- fin_market_backbone(t, tau_c = 0.55)
  s  <- if (n_cross == 1L) tanh((t - 0.45) / 0.08)
        else -tanh((t - 0.35) / 0.07) * tanh((t - 0.75) / 0.07)
  A1 <- amp * (1.20 + 0.25 * sin(2 * pi * t + 1.0))
  A2 <- amp * (1.00 + 0.20 * cos(2 * pi * t + 0.4))
  u  <- c(1.0, 0.5, -0.7)            # value: higher alpha, more size, less momentum
  .to_array(list(mu + .sp(A1 * s, u), mu - .sp(A2 * s, u)))
}

# F2: market integration then fragmentation (e.g. euro-area core / periphery).
#     k1, k2 converge on [0.15, 0.30], are identical on [0.30, 0.60] and split
#     on [0.60, 0.72] into NEW directions (not back to the pre-merge paths).
#     k3 (outside the union) stays separate.  K_eff: 3 -> 2 -> 3.
fin_traj_F2 <- function(t, amp = 1.0) {
  mu <- fin_market_backbone(t, tau_c = 0.66)
  mg <- fin_ct(t, 0.15, 0.30); br <- fin_up(t, 0.60, 0.72)
  cen <- mu + .sp(rep(0.9 * amp, length(t)), c(0.6, 0.3, 0.4))     # merged path
  e1  <- amp * (1.10 + 0.20 * sin(2 * pi * t))
  e2  <- amp * (1.00 + 0.20 * cos(2 * pi * t + 0.7))
  f1  <- amp * (1.00 + 0.15 * sin(3 * pi * t))
  f2  <- amp * (1.30 + 0.20 * cos(3 * pi * t + 0.2))
  k1 <- cen + .sp(mg * e1, c(1.0, 0.4, 0.3))  + .sp(br * f1, c(0.4, 0.8, 0.6))
  k2 <- cen - .sp(mg * e2, c(1.0, 0.4, 0.3))  + .sp(br * f2, c(-1.0, 0.3, -0.9))
  k3 <- mu  - .sp(amp * (1.60 + 0.25 * sin(2 * pi * t + 2)), c(1.0, -0.6, 0.4))
  .to_array(list(k1, k2, k3))
}

# F3: technological disruption, sequential branching.
#     One homogeneous industry on [0, 0.30]; winners split off on [0.30, 0.42];
#     incumbents split into restructured / distressed on [0.62, 0.74].
#     K_eff: 1 -> 2 -> 3.
fin_traj_F3 <- function(t, amp = 1.0) {
  mu <- fin_market_backbone(t, tau_c = 0.50)
  b1 <- fin_up(t, 0.30, 0.42); b2 <- fin_up(t, 0.62, 0.74)
  a1 <- amp * (1.40 + 0.20 * sin(4 * pi * t))
  a2 <- amp * (1.00 + 0.15 * cos(3 * pi * t))
  inc <- mu - .sp(b1 * a2, c(0.8, 0.4, 0.5))                       # incumbents
  k1  <- mu + .sp(b1 * a1, c(1.0, -0.5, 0.8))                      # winners
  k2  <- inc + .sp(b2 * amp * (0.9 + 0.1 * sin(2 * pi * t)), c(0.9, -0.7, -0.3))
  k3  <- inc - .sp(b2 * amp * (1.1 + 0.1 * cos(2 * pi * t)), c(0.9, -0.7, -0.3))
  .to_array(list(k1, k2, k3))
}

# F4: crisis contagion, full cycle.
#     k1 (defensive) crosses k2 at t = 0.20 and never merges.
#     k2, k3, k4 (cyclical sectors) converge on [0.38, 0.46] — "correlations go
#     to one" — are identical on [0.46, 0.56], and re-emerge on [0.56, 0.68]
#     with a DIFFERENT ordering (k4 on top, k3 at the bottom), so labels must
#     be carried through the merged regime.  K_eff: 4 -> 2 -> 4.
fin_traj_F4 <- function(t, amp = 1.0) {
  mu <- fin_market_backbone(t, tau_c = 0.47)
  mg <- fin_ct(t, 0.38, 0.46); br <- fin_up(t, 0.56, 0.68)
  C  <- mu + .sp(rep(-0.5 * amp, length(t)), c(1.0, -0.6, 0.8))   # crisis path
  P2 <- .sp(amp * (1.2 + 0.20 * sin(2 * pi * t)),        c( 1.0, 0.3, 0.2))
  P3 <- .sp(amp * (0.3 + 0.15 * cos(2 * pi * t + 0.5)),  c( 0.6, 0.8, -0.4))
  P4 <- .sp(amp * (-1.0 + 0.20 * sin(2 * pi * t + 1.0)), c( 1.0, -0.2, 0.5))
  Q2 <- .sp(amp * (0.3 + 0.10 * sin(3 * pi * t)),        c( 0.7, 0.6, 0.6))
  Q3 <- .sp(amp * (-1.1 + 0.15 * cos(3 * pi * t)),       c( 1.0, 0.2, 0.7))
  Q4 <- .sp(amp * (1.3 + 0.15 * sin(3 * pi * t + 0.4)),  c( 1.0, -0.4, 0.3))
  k2 <- C + .sp(mg, c(1, 1, 1)) * P2 + .sp(br, c(1, 1, 1)) * Q2
  k3 <- C + .sp(mg, c(1, 1, 1)) * P3 + .sp(br, c(1, 1, 1)) * Q3
  k4 <- C + .sp(mg, c(1, 1, 1)) * P4 + .sp(br, c(1, 1, 1)) * Q4
  # k1 crosses the PRE-crisis path of k2 at t = 0.20 and keeps its own level
  k1 <- C + P2 + .sp(amp * tanh((t - 0.20) / 0.06) * (1.2 + 0.1 * sin(2 * pi * t)),
                     c(-1.0, 0.6, -0.8))
  .to_array(list(k1, k2, k3, k4))
}

FIN_TRAJ <- list(F1 = fin_traj_F1, F2 = fin_traj_F2, F3 = fin_traj_F3, F4 = fin_traj_F4)
FIN_K    <- c(F1 = 2L, F2 = 3L, F3 = 3L, F4 = 4L)
FIN_DESC <- c(F1 = "style rotation: crossing",
              F2 = "integration then fragmentation: merge -> branch",
              F3 = "disruption: sequential branching",
              F4 = "crisis contagion: cross + merge + branch")

# ---- 3. exact effective partition from the design ---------------------------
# Groups are in the same class at t iff their trajectories are equal in R^p
# (up to 1e-9 relative).  Merges are exact by construction, crossings occur at
# isolated instants only, so K_eff(t) is the true number of distinct centres.
fin_effective_partition <- function(G, tol = 1e-9) {
  K <- dim(G)[1]; m <- dim(G)[2]
  scale <- max(abs(G))
  cls <- matrix(NA_integer_, K, m)
  for (tt in seq_len(m)) {
    rep_k <- integer(0)
    for (k in seq_len(K)) {
      hit <- 0L
      for (j in seq_along(rep_k))
        if (sqrt(sum((G[k, tt, ] - G[rep_k[j], tt, ])^2)) <= tol * scale) { hit <- j; break }
      if (hit == 0L) { rep_k <- c(rep_k, k); cls[k, tt] <- length(rep_k) }
      else cls[k, tt] <- hit
    }
  }
  list(class = cls, K_eff = apply(cls, 2L, max))
}

# Change points of K_eff (index where K_eff changes) with direction.
fin_true_events <- function(K_eff, t_seq) {
  d <- diff(K_eff); idx <- which(d != 0) + 1L
  if (!length(idx)) return(data.frame(t_idx = integer(0), t = numeric(0), type = character(0)))
  data.frame(t_idx = idx, t = t_seq[idx], type = ifelse(d[idx - 1L] < 0, "merge", "branch"))
}

# ---- 4. covariates -----------------------------------------------------------
.ar1_panel <- function(n, m, phi, sd = 1) {          # stationary AR(1) per row
  out <- matrix(NA_real_, n, m)
  out[, 1] <- rnorm(n, 0, sd)
  e <- matrix(rnorm(n * m, 0, sd * sqrt(1 - phi^2)), n, m)
  for (tt in 2:m) out[, tt] <- phi * out[, tt - 1] + e[, tt]
  out
}

# Characteristics: SIZE very persistent (phi = 0.98), MOM less (phi = 0.75),
# corr(SIZE, MOM) = rho_x.  Re-standardized cross-sectionally each month, as
# is done with real characteristics.
fin_covariates <- function(n, m, intercept = TRUE, rho_x = -0.2, r = 2L) {
  size <- .ar1_panel(n, m, 0.98)
  mom0 <- .ar1_panel(n, m, 0.75)
  mom  <- rho_x * size + sqrt(1 - rho_x^2) * mom0
  zs   <- function(A) apply(A, 2L, function(v) (v - mean(v)) / sd(v))
  size <- zs(size); mom <- zs(mom)
  p <- if (intercept) 3L else 2L
  X <- array(NA_real_, c(n, m, p))
  if (intercept) { X[, , 1] <- 1; X[, , 2] <- size; X[, , 3] <- mom }
  else           { X[, , 1] <- size; X[, , 2] <- mom }
  Z <- NULL
  if (r > 0L) {
    Z <- array(NA_real_, c(n, m, r))
    Z[, , 1] <- zs(.ar1_panel(n, m, 0.95))                 # VALUE (B/M)
    if (r >= 2L) Z[, , 2] <- zs(.ar1_panel(n, m, 0.90))     # LIQUIDITY
    if (r >= 3L) for (j in 3:r) Z[, , j] <- zs(.ar1_panel(n, m, 0.9))
  }
  list(X = X, Z = Z, size = size)
}

fin_alpha_true <- function(t, r = 2L, tau_c = 0.45) {
  if (r == 0L) return(NULL)
  A <- cbind(0.35 + 0.25 * sin(2 * pi * t + 0.8) - 0.30 * fin_bump(t, tau_c, 0.05),
            -0.15 + 0.10 * cos(3 * pi * t))
  if (r > 2L) A <- cbind(A, matrix(0.1, length(t), r - 2L))
  A[, seq_len(r), drop = FALSE]
}

# ---- 5. memberships: static or sticky Markov style drift ---------------------
fin_memberships <- function(n, m, K, group_probs = rep(1 / K, K),
                            switch_prob = 0, switch_from = 1L) {
  g0 <- sample.int(K, n, replace = TRUE, prob = group_probs)
  G  <- matrix(g0, n, m)
  if (switch_prob > 0 && K > 1L)
    for (i in seq_len(n)) for (tt in max(2L, switch_from):m) {
      cur <- G[i, tt - 1L]
      G[i, tt] <- if (runif(1) < switch_prob) sample(setdiff(seq_len(K), cur), 1L) else cur
    }
  G
}

# ---- 6. errors: sigma_k x crisis volatility x GARCH x (Gaussian | t) + common factor
fin_errors <- function(n, m, t_seq, groups, sigma = 1, sigma_k = NULL,
                       vol_spike = 1, tau_c = 0.45, garch = FALSE,
                       garch_a = 0.08, garch_b = 0.90,
                       dist = c("gaussian", "t"), df_t = 5,
                       common_sd = 0) {
  dist <- match.arg(dist)
  K <- max(groups)
  if (is.null(sigma_k)) sigma_k <- seq(0.8, 1.2, length.out = K)
  v_t <- 1 + vol_spike * fin_bump(t_seq, tau_c, 0.06)          # crisis vol regime
  eta <- if (dist == "gaussian") matrix(rnorm(n * m), n, m)
         else matrix(rt(n * m, df_t) * sqrt((df_t - 2) / df_t), n, m)
  if (garch) {                                                 # unit-variance GARCH(1,1)
    om <- 1 - garch_a - garch_b
    h <- rep(1, n); e_prev <- rep(0, n)
    for (tt in seq_len(m)) {
      if (tt > 1L) h <- om + garch_a * e_prev^2 + garch_b * h
      eta[, tt] <- sqrt(h) * eta[, tt]; e_prev <- eta[, tt]
    }
  }
  sk <- matrix(sigma_k[groups], n, m)
  E  <- sigma * sk * matrix(v_t, n, m, byrow = TRUE) * eta
  if (common_sd > 0) {                                         # omitted market factor
    f_t <- rnorm(m, 0, common_sd * sigma) * v_t
    l_i <- rnorm(n, 1, 0.3)
    E <- E + outer(l_i, f_t)
  }
  E
}

# ---- 7. missing data ----------------------------------------------------------
# All mechanisms mask (Y, X, Z) jointly and keep >= min_obs points per unit.
.calibrate <- function(score, target) {            # intercept a so mean(plogis(a + score)) = target
  f <- function(a) mean(plogis(a + score)) - target
  uniroot(f, c(-30, 30))$root
}
fin_missing_mask <- function(Y, size, mech = c("none", "mcar", "mar", "mnar",
                                               "staggered", "delist"),
                             prop = 0.2, min_obs = 8L) {
  mech <- match.arg(mech)
  n <- nrow(Y); m <- ncol(Y)
  M <- matrix(FALSE, n, m)                        # TRUE = missing
  if (mech == "none" || prop <= 0) return(M)
  if (mech == "mcar") M[] <- runif(n * m) < prop
  if (mech == "mar") {                            # small firms are reported less often
    sc <- -1.0 * size
    M[] <- runif(n * m) < plogis(.calibrate(as.vector(sc), prop) + sc)
  }
  if (mech == "mnar") {                           # bad months are unreported more often
    ys <- (Y - mean(Y)) / sd(Y); sc <- -1.0 * ys
    M[] <- runif(n * m) < plogis(.calibrate(as.vector(sc), prop) + sc)
  }
  if (mech == "staggered") {                      # IPO entry and delisting, every unit
    w <- max(1L, floor(prop * m))                 # E[masked share] ~= prop
    for (i in seq_len(n)) {
      ent <- sample.int(w + 1L, 1L)
      ext <- m - sample.int(w + 1L, 1L) + 1L
      if (ext - ent + 1L < min_obs) ext <- min(m, ent + min_obs - 1L)
      if (ent > 1L) M[i, seq_len(ent - 1L)] <- TRUE
      if (ext < m)  M[i, (ext + 1L):m] <- TRUE
    }
  }
  if (mech == "delist") {                         # survivorship: exit after poor returns (MNAR)
    roll <- t(apply(Y, 1L, function(y) stats::filter(y, rep(1 / 6, 6), sides = 1)))
    roll[is.na(roll)] <- 0
    sc <- -2.0 * (roll - mean(roll)) / sd(roll)
    U  <- matrix(runif(n * m), n, m)              # common random numbers for calibration
    exit_at <- function(a) apply(U < plogis(a + sc), 1L, function(z) {
      e <- which(z); e <- e[e > min_obs]; if (length(e)) e[1] else m + 1L })
    share <- function(a) mean(m + 1L - exit_at(a)) / m
    a <- uniroot(function(a) share(a) - prop, c(-30, 10))$root
    ex <- exit_at(a)
    for (i in seq_len(n)) if (ex[i] <= m) M[i, ex[i]:m] <- TRUE
  }
  for (i in seq_len(n)) if (sum(!M[i, ]) < min_obs) {   # keep enough points per unit
    keep <- sample(which(M[i, ]), min_obs - sum(!M[i, ]))
    M[i, keep] <- FALSE
  }
  M
}

# ---- 8. presets for the noise layer -----------------------------------------
FIN_NOISE <- list(
  clean     = list(vol_spike = 0, garch = FALSE, dist = "gaussian", common_sd = 0,
                   sigma_k_equal = TRUE),
  realistic = list(vol_spike = 1, garch = TRUE,  dist = "t",        common_sd = 0.3,
                   sigma_k_equal = FALSE),
  heavy     = list(vol_spike = 2, garch = TRUE,  dist = "t", df_t = 3.5, common_sd = 0.6,
                   sigma_k_equal = FALSE)
)

# ---- 9. main entry point -------------------------------------------------------
#' Simulate one financial panel.
#' @param scenario   "F1".."F4"
#' @param n, m       units, periods (t_seq = seq(0, 1, length.out = m))
#' @param sigma      base noise sd (SNR knob)
#' @param noise      "clean" | "realistic" | "heavy" (see FIN_NOISE)
#' @param switch_prob per-period style-drift probability (0 = static groups)
#' @param miss_mech  "none","mcar","mar","mnar","staggered","delist"
#' @param miss_prop  target share of missing (i,t) cells
#' @param r          number of homogeneous controls Z (0 = none)
#' @param traj_args  extra args for the trajectory function (e.g. n_cross = 2)
#' @return list in the format used by experiment/ (Y, X, Z, G, beta_true,
#'         true_groups, alpha_true, t_seq, ...) plus exact K_eff, eff_class,
#'         events and the observation mask.
simulate_fin_data <- function(scenario = "F1", n = 100L, m = 60L, sigma = 1,
                              noise = "clean", switch_prob = 0,
                              group_probs = NULL,
                              miss_mech = "none", miss_prop = 0.2,
                              r = 2L, intercept = TRUE, traj_args = list(),
                              seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(scenario %in% names(FIN_TRAJ))
  K <- FIN_K[[scenario]]
  t_seq <- seq(0, 1, length.out = m)
  G <- do.call(FIN_TRAJ[[scenario]], c(list(t = t_seq), traj_args))
  if (!intercept) G <- G[, , -1, drop = FALSE]
  p <- dim(G)[3]
  if (is.null(group_probs)) group_probs <- rep(1 / K, K)
  eff <- fin_effective_partition(G)
  tau_c <- c(F1 = 0.55, F2 = 0.66, F3 = 0.50, F4 = 0.47)[[scenario]]

  grp <- fin_memberships(n, m, K, group_probs, switch_prob)
  cov <- fin_covariates(n, m, intercept = intercept, r = r)
  X <- cov$X; Z <- cov$Z
  alpha <- fin_alpha_true(t_seq, r, tau_c)

  beta_true <- array(NA_real_, c(n, m, p))
  for (tt in seq_len(m)) beta_true[, tt, ] <- G[grp[, tt], tt, , drop = FALSE]
  mu <- apply(X * beta_true, c(1, 2), sum)
  if (!is.null(Z)) mu <- mu + apply(Z * aperm(array(alpha, c(m, r, n)), c(3, 1, 2)), c(1, 2), sum)

  nz <- FIN_NOISE[[noise]]
  sk <- if (isTRUE(nz$sigma_k_equal)) rep(1, K) else seq(0.8, 1.2, length.out = K)
  E <- fin_errors(n, m, t_seq, grp, sigma = sigma, sigma_k = sk,
                  vol_spike = nz$vol_spike, tau_c = tau_c, garch = nz$garch,
                  dist = nz$dist, df_t = if (is.null(nz$df_t)) 5 else nz$df_t,
                  common_sd = nz$common_sd)
  Y <- mu + E

  M <- fin_missing_mask(Y, cov$size, miss_mech, miss_prop)
  Y[M] <- NA
  for (j in seq_len(p)) { tmp <- X[, , j]; tmp[M] <- NA; X[, , j] <- tmp }
  if (!is.null(Z)) for (j in seq_len(r)) { tmp <- Z[, , j]; tmp[M] <- NA; Z[, , j] <- tmp }

  signal <- mean(apply(G, 2L, function(s) mean(apply(s, 2L, var))))   # between-group var
  list(Y = Y, X = X, Z = Z, alpha_true = alpha, beta_true = beta_true,
       true_groups = grp, initial_groups = grp[, 1], G = G, Gamma_true = G,
       t_seq = t_seq, K = K, N = n, TT = m,
       K_eff = eff$K_eff, eff_class = eff$class,
       events = fin_true_events(eff$K_eff, t_seq),
       obs_mask = !M, miss_share = mean(M),
       snr = signal / sigma^2,
       scenario = scenario, noise = noise, sigma = sigma,
       switch_prob = switch_prob, miss_mech = miss_mech, miss_prop = miss_prop,
       traj_type = paste0("fin_", scenario))
}
