sim <- function(n, seed = 2) {
  set.seed(seed)
  b <- sin(seq(0, 8, length.out = n)) + 1
  rpois(n, exp(b + rnorm(n, 0, 0.5)))
}

test_that("split-ELBO update: no block decreases the ELBO", {
  for (w in c("haar", "sym8")) {
    f <- split_smooth(sim(1000), wavelet = w, sigma2 = "split", accel = "none",
                      control = list(trace = TRUE))
    expect_gte(f$worst_relative_drop, -1e-10)
    d <- diff(f$trace$elbo)
    expect_true(all(d >= -1e-9 * abs(f$trace$elbo[-1])))
  }
})

test_that("split-ELBO update with SQUAREM: accepted ELBO sequence is monotone", {
  f <- split_smooth(sim(1000), sigma2 = "split", control = list(trace = TRUE))
  d <- diff(f$trace$elbo)
  expect_true(all(d >= -1e-9 * abs(f$trace$elbo[-1])))
})

test_that("collapsed update: all blocks except the sigma2 step keep the ELBO", {
  f <- split_smooth(sim(1000), sigma2 = "collapsed", accel = "none")
  expect_gte(f$worst_relative_drop, -1e-10)
})

test_that("a fixed sigma2 stays fixed", {
  f <- split_smooth(sim(500), sigma2 = 0.2)
  expect_equal(f$sigma2, 0.2)
  expect_equal(f$settings$sigma2, "fixed")
})
