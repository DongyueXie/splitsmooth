test_that("every method returns a finite nonnegative curve of the right length", {
  skip_if_not_installed("smashr"); skip_if_not_installed("ashr"); skip_if_not_installed("mgcv")
  set.seed(5); n <- 256
  y <- rpois(n, exp(log(3) * (seq_len(n) > 100 & seq_len(n) < 180) + 1 + rnorm(n, 0, 0.3)))
  for (m in smoother_methods()) {
    f <- fit_smoother(y, m)
    expect_identical(f$status, "ok", label = m)
    expect_length(f$fitted, n)
    expect_true(all(is.finite(f$fitted) & f$fitted >= 0), label = m)
  }
})

test_that("errors are reported, not hidden", {
  f <- fit_smoother(c(1, 2, -1, 3, 4, 5), "split_haar_collapsed")
  expect_identical(f$status, "error")
  expect_true(all(is.na(f$fitted)))
})
