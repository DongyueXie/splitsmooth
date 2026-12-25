# Documentation for these functions is in man/ (hand-written Rd).
split_smooth <- function(y, exposure = 1, wavelet = c("haar", "sym8"),
                         sigma2 = c("split", "collapsed"), sigma2_init = 0.5,
                         tol = 1e-5, tol_sigma2 = 1e-5, maxiter = 100L,
                         accel = c("squarem", "none"), threads = 1L, control = list()) {
  call <- match.call()
  wavelet <- match.arg(wavelet); accel <- match.arg(accel)
  if (is.numeric(sigma2)) {
    if (length(sigma2) != 1L || !is.finite(sigma2) || sigma2 <= 0)
      stop("a fixed sigma2 must be one positive number")
    t_mode <- "fixed"; t0 <- sigma2
  } else {
    t_mode <- match.arg(sigma2); t0 <- sigma2_init
    if (!is.finite(t0) || t0 <= 0) stop("sigma2_init must be positive")
  }
  ctl <- list(mixsd = c(0, 2^seq(-5, 5)), em_steps = 2L, sigma2_min = 1e-10, audit = TRUE,
              trace = FALSE, decompose = FALSE, collapsed_bound = TRUE, keep_state = FALSE)
  bad <- setdiff(names(control), names(ctl))
  if (length(bad)) stop("unknown control setting(s): ", paste(bad, collapse = ", "))
  ctl[names(control)] <- control

  y <- as.numeric(y); n_obs <- length(y)
  if (length(exposure) == 1L) exposure <- rep(exposure, n_obs)
  exposure <- as.numeric(exposure)
  if (length(exposure) != n_obs) stop("exposure must be a scalar or have the length of y")
  if (any(!is.finite(exposure) | exposure < 0)) stop("exposure must be finite and nonnegative")
  if (any(y[!is.na(y)] < 0) || any(!is.finite(y[!is.na(y)]))) stop("counts must be finite and nonnegative")
  if (any(y[!is.na(y)] != round(y[!is.na(y)]))) warning("non-integer counts")
  exposure[is.na(y)] <- 0; y[is.na(y) | !(exposure > 0)] <- 0
  if (sum(exposure > 0) == 0) stop("no observed counts")

  plan <- .ndwt_plan(n_obs, wavelet)
  n <- plan$n
  left <- (n - n_obs) %/% 2L; idx <- left + seq_len(n_obs)
  y_full <- numeric(n); e_full <- numeric(n); y_full[idx] <- y; e_full[idx] <- exposure

  set_ndwt_threads(as.integer(threads)); on.exit(set_ndwt_threads(1L), add = TRUE)
  st0 <- proc.time()[["elapsed"]]
  core <- .split_core(y_full, e_full, plan, t_mode, t0, ctl$mixsd, as.integer(maxiter), tol,
                      tol_sigma2, as.integer(ctl$em_steps), ctl$sigma2_min, accel, ctl$audit,
                      ctl$trace)
  cur <- core$cur; st <- cur$state
  vd <- .eb_var(st, plan, ctl$decompose)
  cb <- if (ctl$collapsed_bound)
    .collapsed_bound(y_full, st$mean, vd$var, cur$t, e_full, st$kl) else NA_real_
  runtime <- proc.time()[["elapsed"]] - st0

  fit <- list(fitted = exp(st$mean[idx]), mean_log = st$mean[idx], var_log = vd$var[idx],
              mu_mean = cur$a[idx], mu_var = cur$v[idx], sigma2 = cur$t,
              elbo = cur$F, collapsed_bound = cb,
              converged = core$converged, iterations = core$sweeps,
              prior = list(weights = st$pi, mixsd = ctl$mixsd),
              n = n_obs, n_unobserved = sum(!(e_full > 0)), index = idx,
              squarem = c(tried = core$tried, accepted = core$accepted),
              worst_relative_drop = core$worst, runtime = runtime,
              settings = list(wavelet = wavelet, sigma2 = t_mode, sigma2_init = t0, tol = tol,
                              tol_sigma2 = tol_sigma2, maxiter = as.integer(maxiter),
                              accel = accel, threads = as.integer(threads), control = ctl,
                              transform_length = n),
              call = call)
  if (ctl$decompose) { fit$var_within <- vd$within[idx]; fit$var_between <- vd$between[idx] }
  if (ctl$trace) fit$trace <- core$trace
  if (ctl$keep_state) fit$state <- st
  class(fit) <- "split_smooth"
  fit
}

print.split_smooth <- function(x, ...) {
  s <- x$settings
  cat("split_smooth fit: n = ", x$n, " (", s$wavelet, " wavelet, ", s$sigma2,
      " sigma2 update)\n", sep = "")
  cat("  sigma2 = ", format(x$sigma2, digits = 4), ",  ELBO = ", format(x$elbo, digits = 8),
      "\n", sep = "")
  cat("  ", if (x$converged) "converged" else "stopped at the sweep cap", " after ",
      x$iterations, " sweeps (", format(x$runtime, digits = 3), " s)\n", sep = "")
  if (x$n_unobserved > 0)
    cat("  ", x$n_unobserved, " unobserved positions in the length-", s$transform_length,
        " transform\n", sep = "")
  invisible(x)
}

fitted.split_smooth <- function(object, ...) object$fitted

plot.split_smooth <- function(x, y = NULL, exposure = 1, ...) {
  if (is.null(y)) y <- tryCatch(eval(x$call$y, parent.frame()), error = function(e) NULL)
  i <- seq_len(x$n)
  if (!is.null(y)) {
    graphics::plot(i, y/exposure, pch = 20, col = "grey60", xlab = "position",
                   ylab = "count / exposure", ...)
    graphics::lines(i, x$fitted, lwd = 2, col = "firebrick")
  } else {
    graphics::plot(i, x$fitted, type = "l", lwd = 2, col = "firebrick", xlab = "position",
                   ylab = "intensity", ...)
  }
  invisible(x)
}
