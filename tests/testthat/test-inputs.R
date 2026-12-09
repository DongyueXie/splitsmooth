test_that("bad inputs are rejected", {
  expect_error(split_smooth(c(1, 2, -1, 3, 4)), "nonnegative")
  expect_error(split_smooth(1:10, exposure = 1:3), "exposure")
  expect_error(split_smooth(1:10, control = list(foo = 1)), "unknown control")
  expect_error(split_smooth(1:10, sigma2 = -1), "positive")
  expect_error(split_smooth(1:3), "at least 4")
  expect_error(split_smooth(rep(NA, 10)), "no observed")
  expect_warning(split_smooth(c(1.5, 2, 3, 4, 5, 6)), "non-integer")
})

test_that("threads do not change the fit beyond rounding", {
  set.seed(3); y <- rpois(2048, 5)
  f1 <- split_smooth(y, wavelet = "sym8", threads = 1)
  f2 <- split_smooth(y, wavelet = "sym8", threads = 2)
  expect_equal(f1$elbo, f2$elbo, tolerance = 1e-10)
  expect_equal(f1$fitted, f2$fitted, tolerance = 1e-10)
})

test_that("print and fitted methods work", {
  set.seed(4); y <- rpois(200, 3)
  f <- split_smooth(y)
  expect_output(print(f), "split_smooth fit")
  expect_identical(fitted(f), f$fitted)
})
