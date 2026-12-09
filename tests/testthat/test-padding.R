sim <- function(n, seed = 1) {
  set.seed(seed)
  b <- log(4) * (seq_len(n) > n/3 & seq_len(n) < 2*n/3) + log(2)
  rpois(n, exp(b + rnorm(n, 0, 0.3)))
}

test_that("a power-of-two length is never padded", {
  f <- split_smooth(sim(512))
  expect_equal(f$n_unobserved, 0L)
  expect_equal(f$settings$transform_length, 512)
  expect_length(f$fitted, 512)
})

test_that("other lengths are padded to the next power of two and unpadded on output", {
  for (n in c(5L, 100L, 513L, 1000L)) {
    f <- split_smooth(sim(n))
    N <- 2^ceiling(log2(n))
    expect_equal(f$settings$transform_length, N)
    expect_equal(f$n_unobserved, N - n)
    expect_length(f$fitted, n); expect_length(f$var_log, n); expect_length(f$mu_mean, n)
    expect_true(all(is.finite(f$fitted)))
    expect_equal(length(f$index), n)
  }
})

test_that("NA and zero-exposure positions are unobserved, and equivalent", {
  y <- sim(256); ya <- y; ya[50:60] <- NA
  e <- rep(1, 256); e[50:60] <- 0
  f1 <- split_smooth(ya)
  f2 <- split_smooth(y, exposure = e)
  expect_equal(f1$n_unobserved, 11L)
  expect_equal(f1$elbo, f2$elbo)
  expect_equal(f1$fitted, f2$fitted)
  # unobserved positions: q(mu) = N(E b, sigma2), from the last local step, which
  # used the previous sweep's E b and sigma2 (equal up to the convergence tolerance)
  expect_equal(f1$mu_mean[50:60], f1$mean_log[50:60], tolerance = 1e-2)
  expect_equal(f1$mu_var[50:60], rep(f1$sigma2, 11), tolerance = 1e-2)
  expect_equal(length(unique(round(f1$mu_var[50:60], 12))), 1L)
})

test_that("scalar and vector exposure give the same fit", {
  y <- sim(300)
  expect_equal(split_smooth(y, exposure = 2)$elbo, split_smooth(y, exposure = rep(2, 300))$elbo)
})
