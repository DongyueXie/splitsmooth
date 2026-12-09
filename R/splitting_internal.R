# Poisson splitting: local q(mu) step, Gaussian EB block, sigma2 step, ELBO.

.full_elbo <- function(y, a, v, t, state, exposure) {
  o <- exposure > 0                     # unobserved positions carry no likelihood term
  sum(y[o]*(log(exposure[o]) + a[o]) - exposure[o]*exp(a[o] + v[o]/2) - lgamma(y[o] + 1)) +
    sum(log(2*pi*exp(1)*v))/2 - sum(v)/(2*t) + .gaus_elbo_value(a, t, state)
}

.gh <- function(k) {                    # Gauss-Hermite nodes and weights
  i <- seq_len(k - 1L); b <- sqrt(i/2)
  M <- matrix(0, k, k); M[cbind(i, i + 1L)] <- b; M[cbind(i + 1L, i)] <- b
  e <- eigen(M, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi)*e$vectors[1, ]^2)
}

# Collapsed bound: sum_i E_q(b) log p(y_i | b_i; sigma2) - KL(q(b) || g).
.collapsed_bound <- function(y, mean, var, t, exposure, kl) {
  go <- .gh(20L); gi <- .gh(24L)
  collapsed_ell(y, mean, var, t, exposure, go$x, go$w, gi$x, gi$w) - kl
}

# One sweep: q(mu) -> EB block -> sigma2. Depends on the previous sweep only
# through (E b, sigma2, prior weights), the parameter SQUAREM extrapolates.
.sweep <- function(y, plan, t_mode, cur, exposure, mixsd, em_steps, t_min, audit) {
  t <- cur$t; state <- cur$state
  lp <- local_poisson(y, state$mean, t, exposure)
  a <- lp$mean; v <- lp$var
  if (!is.null(audit)) audit$check(a, v, t, state, "observation_q")
  cb <- if (is.null(audit)) NULL else function(st, block) audit$check(a, v, t, st, block)
  state <- .gaus_eb(a, t, state, plan, mixsd, em_steps, callback = cb)
  if (t_mode == "split") {
    t <- max(t_min, (sum((a - state$mean)^2 + v) + state$sumvar)/plan$n)
  } else if (t_mode == "collapsed") {
    state$var <- .eb_var(state, plan)$var
    t <- max(t_min, mean((a - state$mean)^2 + v + (1 - v/t)^2*state$var))
  }
  F <- .full_elbo(y, a, v, t, state, exposure)
  if (!is.null(audit)) audit$check(a, v, t, state, "sigma2", F)
  list(state = state, t = t, a = a, v = v, F = F)
}

.theta <- function(cur) c(cur$state$mean, log(cur$t), log(cur$state$pi))
.set_theta <- function(cur, th, n, t_min) {
  K <- nrow(cur$state$pi); J <- ncol(cur$state$pi)
  cur$state$mean <- th[seq_len(n)]
  cur$t <- max(t_min, exp(th[n + 1L]))
  lp <- matrix(th[n + 1L + seq_len(K*J)], K, J)
  cur$state$pi <- apply(lp, 2L, function(l) .wmstep(exp(l - max(l))/sum(exp(l - max(l)))))
  cur
}

# Core fit on the padded length-N field. Returns the full-length state.
.split_core <- function(y, exposure, plan, t_mode, t0, mixsd, maxiter, tol, tol_t,
                        em_steps, t_min, accel, audit, trace) {
  n <- plan$n; obs <- exposure > 0
  a0 <- rep(0, n); a0[obs] <- log((y[obs] + 0.5)/exposure[obs]); a0[!obs] <- mean(a0[obs])
  cur <- list(state = .eb_initial(a0, t0, mixsd, plan), t = t0, a = a0, v = rep(0.2, n))
  cur$F <- .full_elbo(y, cur$a, cur$v, cur$t, cur$state, exposure)
  # Block-level audit of F within plain sweeps (sigma2 step excluded in collapsed mode).
  aud <- NULL
  if (audit) {
    aud <- new.env()
    aud$worst <- 0; aud$f <- cur$F
    aud$check <- function(a, v, t, st, block, F = NULL) {
      if (is.null(F)) F <- .full_elbo(y, a, v, t, st, exposure)
      if (!is.finite(F)) stop("Non-finite ELBO at ", block)
      if (!(block == "sigma2" && t_mode == "collapsed") && !is.null(aud$f))
        aud$worst <- min(aud$worst, (F - aud$f)/(1 + abs(aud$f)))
      aud$f <- F
    }
  }
  sweep <- function(c, use_audit = TRUE) {
    if (!is.null(aud)) aud$f <- if (use_audit) c$F else NULL
    .sweep(y, plan, t_mode, c, exposure, mixsd, em_steps, t_min, if (use_audit) aud else NULL)
  }
  done <- function(old, new) {
    df <- abs(new$F - old$F) <= tol*(1 + abs(old$F))
    dt <- t_mode == "collapsed" && abs(new$t - old$t) <= tol_t*old$t
    df || dt
  }
  sweeps <- 0L; converged <- FALSE; tr <- list(); accepted <- 0L; tried <- 0L
  stepmax <- 1; mstep <- 4
  rec <- function(c, kind) if (trace) tr[[length(tr) + 1L]] <<-
    data.frame(sweep = sweeps, sigma2 = c$t, elbo = c$F, step = kind)
  while (sweeps < maxiter) {
    if (accel == "none" || maxiter - sweeps < 3L) {
      nxt <- sweep(cur); sweeps <- sweeps + 1L; rec(nxt, "plain")
    } else {
      th0 <- .theta(cur)
      p1 <- sweep(cur); p2 <- sweep(p1); sweeps <- sweeps + 2L
      r <- .theta(p1) - th0; vv <- .theta(p2) - 2*.theta(p1) + th0
      alpha <- -sqrt(sum(r^2))/sqrt(sum(vv^2))
      nxt <- p2; kind <- "plain2"
      if (is.finite(alpha) && alpha < -1) {
        alpha <- max(-stepmax, alpha)
        tried <- tried + 1L
        p3 <- tryCatch(sweep(.set_theta(cur, th0 - 2*alpha*r + alpha^2*vv, n, t_min), FALSE),
                       error = function(e) NULL)
        sweeps <- sweeps + 1L
        if (!is.null(p3) && is.finite(p3$F) && p3$F >= p2$F) {
          nxt <- p3; accepted <- accepted + 1L; kind <- "squarem"
          if (alpha == -stepmax) stepmax <- mstep*stepmax
        } else {
          stepmax <- max(1, stepmax/mstep)
        }
      }
      rec(nxt, kind)
    }
    stop_now <- done(cur, nxt)
    cur <- nxt
    if (stop_now) { converged <- TRUE; break }
  }
  list(cur = cur, converged = converged, sweeps = sweeps, accepted = accepted, tried = tried,
       worst = if (is.null(aud)) NA_real_ else aud$worst,
       trace = if (trace) do.call(rbind, tr) else NULL)
}
