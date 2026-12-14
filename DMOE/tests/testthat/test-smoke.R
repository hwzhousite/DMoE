sim_panel <- function(n = 30, m = 20, K = 2L, seed = 1) {
  set.seed(seed)
  tt <- seq(0, 1, length.out = m)
  G <- array(0.5, c(K, m, 2)); G[1, , 1] <- sin(2 * pi * tt); G[2, , 1] <- -sin(2 * pi * tt)
  grp <- rep(seq_len(K), length.out = n)
  X <- array(rnorm(n * m * 2), c(n, m, 2)); X[, , 2] <- 1
  Y <- matrix(NA_real_, n, m)
  for (i in seq_len(n)) for (t in seq_len(m))
    Y[i, t] <- sum(X[i, t, ] * G[grp[i], t, ]) + rnorm(1, sd = 0.3)
  list(Y = Y, X = X, grp = grp)
}

test_that("adaptive_fusion_em runs and returns group labels", {
  d <- sim_panel()
  capture.output(f <- adaptive_fusion_em(d$Y, d$X, NULL, K = 2L, max_iter = 3L))
  expect_true(is.list(f))
  expect_equal(dim(f$group_matrix), dim(d$Y))
})

test_that("E_step matches the kernel formula for integer and non-integer delta", {
  set.seed(1); n <- 5L; m <- 10L
  X <- array(rnorm(n * m), c(n, m, 1)); Y <- matrix(rnorm(n * m), n, m)
  B <- make_bspline_basis(m)
  Th <- list(matrix(rnorm(6), 1, 6), matrix(rnorm(6), 1, 6)); s2 <- c(1, 2)
  mu <- lapply(Th, function(T) compute_mu_het(T, B, X))
  ref <- function(delta) {
    out <- array(NA_real_, c(n, m, 2))
    for (i in seq_len(n)) for (t in seq_len(m)) {
      lp <- sapply(1:2, function(k) {
        w <- pmax(0, 1 - ((t - seq_len(m)) / delta)^2)
        log(0.5) + sum(w * dnorm(Y[i, ], mu[[k]][i, ], sqrt(s2[k]), log = TRUE))
      })
      lp <- lp - max(lp); out[i, t, ] <- exp(lp) / sum(exp(lp))
    }
    out
  }
  for (dl in c(1, 1.5, 2.5, 3, 4.2))
    expect_equal(E_step(Y, X, NULL, NULL, B, Th, s2, c(0.5, 0.5), delta = dl),
                 ref(dl), tolerance = 1e-10)
})

test_that("init_params handles tied early-period quantiles", {
  d <- sim_panel(n = 40)
  Y <- matrix(rep(c(0, 0, 0, 1), length.out = 40), 40, 20)
  B <- make_bspline_basis(20)
  ini <- init_params(Y, d$X, NULL, B, K = 4L)
  expect_length(ini$Theta, 4L)
  expect_true(all(vapply(ini$Theta, function(T) all(is.finite(T)), TRUE)))
})
