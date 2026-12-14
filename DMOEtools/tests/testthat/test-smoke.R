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

test_that("baselines run and return group labels", {
  d <- sim_panel()
  g <- fit_indiv_spline(d$Y, d$X, NULL, K = 2L, df = 6L)
  expect_length(g$subject_group, nrow(d$Y))
  h <- fit_flexmix(d$Y, d$X, NULL, K = 2L, df = 6L, n_start = 1L)
  expect_length(h$subject_group, nrow(d$Y))
})

test_that("real-data estimator follows the backtest contract", {
  d <- sim_panel()
  r <- est_homogeneous(d$Y, d$X, ncol(d$Y) + 1L)
  expect_length(r$beta, dim(d$X)[3] + 1L)
})

test_that("source_rmd loads R chunks only", {
  f <- tempfile(fileext = ".Rmd")
  writeLines(c("text", "```{r}", "zz_test_val <- 42", "```",
               "```{r, eval=FALSE}", "stop('no')", "```"), f)
  e <- new.env()
  source_rmd(f, envir = e)
  expect_equal(e$zz_test_val, 42)
})

test_that(".align_to_ref recovers a permuted labelling for K = 3 and 4", {
  for (K in 3:4) {
    ref <- rep(seq_len(K), each = 5)
    p <- c(2:K, 1L)                       # cyclic relabel
    expect_equal(DMOEtools:::.align_to_ref(p[ref], ref, K), ref)
  }
})

test_that("align_timewise_gamma does not depend on global K / M", {
  K <- 3L; M <- 6L; p <- 1L
  Gt <- array(rep(c(-1, 0, 1), M), c(K, M, p))
  fit <- list(Gamma_hat = Gt[c(3, 1, 2), , , drop = FALSE])
  out <- align_timewise_gamma(fit, list(G = Gt))   # no global K/M exists here
  expect_equal(out$Gamma, Gt)
})
