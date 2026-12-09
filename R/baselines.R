# Competitor smoothers for the comparison study. Thin wrappers around smashr
# (smash.poiss, smash.gaus), ashr (ash_pois) and mgcv, with the reviewed repairs:
#   * VST: bias-aware inverse of E sqrt(Y + 3/8) instead of square-minus-3/8;
#   * likelihood expansion: nonnegative nugget update by direct maximization
#     (the original root search could cross poles and searched negative values);
#   * per-fit error handling and output validation (see fit_smoother).
# Each returns list(fitted = structural intensity per unit exposure, ...).

.need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is needed for this method")
}

.scalar_exposure <- function(exposure, method) {
  if (length(unique(exposure)) != 1L)
    stop(method, " supports a constant exposure only")
  exposure[1]
}

.sd_est_diff2 <- function(x) {
  n <- length(x)
  sqrt(2/(3*(n - 2))*sum((x[1:(n - 2)]/2 - x[2:(n - 1)] + x[3:n]/2)^2))
}

# ---- SMASH-Poisson
.fit_smash <- function(y, exposure) {
  .need("smashr"); s <- .scalar_exposure(exposure, "smash")
  list(fitted = smashr::smash.poiss(y)/s)
}

# ---- VST + Gaussian SMASH with the expectation inverse
.anscombe_expectation <- function(kappa, tail_probability = 1e-14) {
  vapply(kappa, function(k) {
    if (k == 0) return(sqrt(3/8))
    lo <- stats::qpois(tail_probability/2, k); hi <- stats::qpois(1 - tail_probability/2, k)
    yy <- seq.int(lo, hi)
    sum(sqrt(yy + 3/8)*stats::dpois(yy, k))
  }, numeric(1))
}

.vst_cache <- new.env(parent = emptyenv())

.vst_table <- function(max_rate = 512, points = 6001L) {
  started <- proc.time()[["elapsed"]]
  rate <- c(0, exp(seq(log(1e-8), log(max_rate), length.out = points - 1L)))
  tr <- .anscombe_expectation(rate)
  stopifnot(all(diff(tr) > 0))
  list(rate = rate, transformed = tr, inverse = stats::splinefun(tr, rate, method = "monoH.FC"),
       max_rate = max_rate, setup_seconds = proc.time()[["elapsed"]] - started)
}

# Inverse of a(kappa) = E sqrt(Y + 3/8), Y ~ Poisson(kappa); 0 at or below a(0).
# The table is built once per session (cold-start cost in vst_setup_seconds())
# and extended by doubling when a fit needs larger rates.
.vst_inverse <- function(a) {
  if (is.null(.vst_cache$table)) { .vst_cache$table <- .vst_table(); .vst_cache$extensions <- 0L }
  ext <- 0L
  while (max(a) > utils::tail(.vst_cache$table$transformed, 1)) {
    .vst_cache$table <- .vst_table(.vst_cache$table$max_rate*2)
    .vst_cache$extensions <- .vst_cache$extensions + 1L; ext <- ext + 1L
  }
  out <- numeric(length(a)); pos <- a > sqrt(3/8)
  out[pos] <- .vst_cache$table$inverse(a[pos])
  list(rate = out, extensions = ext)
}

vst_setup_seconds <- function() {
  if (is.null(.vst_cache$table)) NA_real_ else .vst_cache$table$setup_seconds
}

.fit_vst <- function(y, exposure) {
  .need("smashr"); s <- .scalar_exposure(exposure, "vst")
  z <- sqrt(y + 3/8)
  noise_sd <- max(.sd_est_diff2(z), 0.5)
  tm <- smashr::smash.gaus(z, sigma = noise_sd)
  inv <- .vst_inverse(tm)
  list(fitted = inv$rate/s, transformed_mean = tm, noise_sd = noise_sd,
       table_extensions = inv$extensions)
}

# ---- likelihood expansion with nugget (Gaussian SMASH on the expanded data)
# Maximize the conditional Gaussian likelihood over the nugget v >= 0.
.nugget_update <- function(y, mean, st) {
  r2 <- (y - mean)^2; upper <- max(r2)
  obj <- function(v) sum(log(st^2 + v) + r2/(st^2 + v))/2
  if (upper == 0) return(0)
  scale <- max(stats::median(st^2), .Machine$double.eps)
  grid <- scale*expm1(seq(0, log1p(upper/scale), length.out = 257L))
  val <- vapply(grid, obj, numeric(1))
  loc <- which(val[2:256] <= val[1:255] & val[2:256] <= val[3:257]) + 1L
  cand <- c(0, upper)
  for (i in loc) cand <- c(cand, stats::optimize(obj, c(grid[i - 1L], grid[i + 1L]), tol = 1e-10)$minimum)
  cand[which.min(vapply(cand, obj, numeric(1)))]
}

.fit_lik_exp <- function(y, exposure, maxiter = 2L, tol = 1e-2) {
  .need("smashr"); .need("ashr")
  n0 <- length(y); s <- exposure
  if (2^ceiling(log2(n0)) != n0) {           # smashr's native handling: reflect
    r <- smashr::reflect(y); y <- r$x; idx <- r$idx
    s <- smashr::reflect(s)$x
  } else idx <- seq_len(n0)
  lam <- y/s
  if (min(y) < 1) {
    pm <- ashr::ash_pois(y, scale = s, link = "identity")$result$PosteriorMean
    lam[y < 1] <- pm[y < 1]
  }
  st <- sqrt(1/(s*lam)); z <- log(lam) + (y - s*lam)/(s*lam)
  nug <- max(0, .sd_est_diff2(z)^2); trace <- nug
  smooth <- function(v) smashr::smash.gaus(z, sigma = sqrt(st^2 + v), filter.number = 1,
                                           family = "DaubExPhase", post.var = TRUE)
  for (it in seq_len(maxiter)) {
    fit <- smooth(nug)
    nxt <- .nugget_update(z, fit$mu.est, st)
    trace <- c(trace, nxt); d <- abs(nxt - nug); nug <- nxt
    if (d <= tol) break
  }
  fit <- smooth(nug)                         # final mean at the reported nugget
  list(fitted = exp(fit$mu.est[idx]), sigma2 = nug, sigma2_trace = trace,
       iterations = length(trace) - 1L)
}

# ---- two-step SMASH: Poisson smoothing, then heteroskedastic Gaussian SMASH
.fit_two_step <- function(y, exposure) {
  .need("smashr"); s <- .scalar_exposure(exposure, "two_step")
  lx <- smashr::smash.poiss(y, log = TRUE)
  fit <- smashr::smash.gaus(lx, v.est = TRUE, joint = TRUE, homoskedastic = FALSE)
  list(fitted = exp(fit$mu.res)/s)
}

# ---- NB-GAM and adaptive NB-GAM (REML), with basis-dimension checks
.fit_gam <- function(y, exposure, adaptive = FALSE, seed = 1L) {
  .need("mgcv")
  n <- length(y)
  dat <- data.frame(y = y, x = seq(0, 1, length.out = n), exposure = exposure)
  K <- min(100L, floor(n/4)); maxK <- min(400L, floor(n/2))
  hist <- list()
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  repeat {
    form <- stats::as.formula(sprintf("y ~ s(x, bs = '%s', k = %d%s) + offset(log(exposure))",
                                      if (adaptive) "ad" else "ps", K, if (adaptive) ", m = 5" else ""))
    environment(form) <- list2env(list(s = mgcv::s))
    fit <- mgcv::gam(form, data = dat, family = mgcv::nb(link = "log"), method = "REML",
                     control = mgcv::gam.control(nthreads = 1L))
    set.seed(seed)
    chk <- mgcv::k.check(fit, subsample = 5000L, n.rep = 400L)
    edf <- as.numeric(chk[1, "edf"]); ki <- as.numeric(chk[1, "k-index"]); p <- as.numeric(chk[1, "p-value"])
    flag <- edf > 0.8*(K - 1) || (is.finite(ki) && is.finite(p) && ki < 1 && p < 0.05)
    hist[[length(hist) + 1L]] <- data.frame(K = K, edf = edf, k_index = ki, p_value = p, flag = flag)
    if (!flag || K == maxK) break
    K <- min(2L*K, maxK)
  }
  theta <- fit$family$getTheta(TRUE)
  if (length(theta) != 1L || !(theta > 0)) stop("invalid NB size")
  lm <- as.numeric(stats::predict(fit, type = "link"))     # includes log exposure
  corr <- if (is.infinite(theta)) 0 else digamma(theta) - log(theta)
  list(fitted = exp(lm + corr)/exposure, count_mean = exp(lm), theta = theta,
       converged = isTRUE(fit$converged) && identical(fit$outer.info$conv, "full convergence"),
       iterations = fit$outer.info$iter, basis_K = K, basis_cap_flag = flag && K == maxK,
       basis_history = do.call(rbind, hist))
}
