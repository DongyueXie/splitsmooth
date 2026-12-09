# Agreement with the two validated implementations (same model and updates).
test_that("matches the dense reference over 5 plain sweeps (n = 64, 256)", {
  ref <- readRDS(test_path("fixtures", "dense_reference.rds"))
  for (r in ref) {
    f <- split_smooth(r$y, wavelet = r$wavelet, sigma2 = r$mode, maxiter = 5L, tol = 0,
                      tol_sigma2 = 0, accel = "none")
    lab <- paste(r$n, r$wavelet, r$mode)
    expect_equal(f$elbo, r$elbo, tolerance = 1e-9, label = paste("ELBO", lab))
    expect_equal(f$sigma2, r$sigma2, tolerance = 1e-9, label = paste("sigma2", lab))
    expect_equal(f$mean_log, r$mean, tolerance = 1e-9, label = paste("mean", lab))
    expect_equal(f$var_log, r$var, tolerance = 1e-8, label = paste("var", lab))
    expect_equal(f$collapsed_bound, r$collapsed, tolerance = 1e-9, label = paste("bound", lab))
  }
})

test_that("matches the validated fast code at the study settings", {
  ref <- readRDS(test_path("fixtures", "fast_reference.rds"))
  for (nm in names(ref)) {
    r <- ref[[nm]]
    f <- split_smooth(r$y, wavelet = r$wavelet, sigma2 = r$mode)
    expect_equal(f$iterations, r$iterations, label = paste("sweeps", nm))
    expect_equal(f$converged, r$converged, label = paste("converged", nm))
    expect_equal(f$elbo, r$elbo, tolerance = 1e-9, label = paste("ELBO", nm))
    expect_equal(f$sigma2, r$sigma2, tolerance = 1e-8, label = paste("sigma2", nm))
    expect_equal(f$mean_log, r$mean, tolerance = 1e-8, label = paste("mean", nm))
    expect_equal(f$var_log, r$var, tolerance = 1e-7, label = paste("var", nm))
    expect_equal(f$n_unobserved, r$n_unobserved, label = paste("unobserved", nm))
  }
})
