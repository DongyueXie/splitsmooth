# Common interface for the comparison study: the four splitting methods and six
# competitors, one schema, per-fit error handling and output validation.

.split_methods <- c(split_haar_split = "haar:split", split_haar_collapsed = "haar:collapsed",
                    split_sym8_split = "sym8:split", split_sym8_collapsed = "sym8:collapsed")

smoother_methods <- function() {
  c(names(.split_methods), "smash", "vst", "lik_exp", "two_step", "nb_gam", "adaptive_nb_gam")
}

fit_smoother <- function(y, method, exposure = 1, ...) {
  stopifnot(length(method) == 1L, method %in% smoother_methods())
  if (length(exposure) == 1L) exposure <- rep(exposure, length(y))
  t0 <- proc.time()
  res <- tryCatch({
    out <- if (method %in% names(.split_methods)) {
      wm <- strsplit(.split_methods[[method]], ":")[[1]]
      f <- split_smooth(y, exposure = exposure, wavelet = wm[1], sigma2 = wm[2], ...)
      list(fitted = f$fitted, sigma2 = f$sigma2, converged = f$converged,
           iterations = f$iterations, cap_hit = !f$converged, elbo = f$elbo,
           worst_relative_drop = f$worst_relative_drop)
    } else switch(method,
      smash = .fit_smash(y, exposure),
      vst = .fit_vst(y, exposure),
      lik_exp = .fit_lik_exp(y, exposure),
      two_step = .fit_two_step(y, exposure),
      nb_gam = .fit_gam(y, exposure, adaptive = FALSE, ...),
      adaptive_nb_gam = .fit_gam(y, exposure, adaptive = TRUE, ...))
    if (length(out$fitted) != length(y)) stop("output has the wrong length")
    if (any(!is.finite(out$fitted))) stop("nonfinite fitted values")
    neg <- out$fitted < 0
    out$negative_fraction <- mean(neg)
    out$fitted[neg] <- 0                     # fixed nonnegativity projection
    out$status <- "ok"; out
  }, error = function(e) list(fitted = rep(NA_real_, length(y)), status = "error",
                              error = conditionMessage(e)))
  tm <- proc.time() - t0
  res$method <- method
  res$seconds <- tm[["elapsed"]]
  res$cpu_seconds <- tm[["user.self"]] + tm[["sys.self"]]
  res
}
