# Gaussian NDWT empirical Bayes block: exact coordinate ascent on the Gaussian
# ELBO (intercept, coefficient posterior, prior weights). All functions work on
# the stationary transform (C++), with no n x n matrix.

.wmstep <- function(mass, floor = 1e-12) {   # exact M-step on the floored simplex
  p <- rep(floor, length(mass)); free <- rep(TRUE, length(mass))
  repeat {
    cand <- mass[free]/sum(mass[free])*(1 - sum(!free)*floor)
    small <- cand < floor
    if (!any(small)) { p[free] <- cand; return(p) }
    free[which(free)[small]] <- FALSE
  }
}

.kl_total <- function(state, J) {
  sum((state$klbase - colSums(state$rsum*log(state$pi)))/2^seq_len(J))
}

# Sum over positions of Var b, by Parseval.
.sumvar <- function(state, J) {
  sum(state$ss/2^seq_len(J)) - sum((state$mean - state$alpha)^2)
}

.q_step <- function(Z, t, state, plan) {
  p <- ash_post_levels(Z, t, state$pi, state$mixsd)
  state$Dm <- p$Dm; state$Dv <- p$Dv; state$rsum <- p$rsum; state$klbase <- p$klbase
  state$ss <- p$ss
  state$mean <- iswt_mean(state$Dm, plan$h, plan$g) + state$alpha
  state$sumvar <- .sumvar(state, plan$J)
  state$kl <- .kl_total(state, plan$J)
  state$var <- NULL                    # per-position variance is stale
  state
}

.gaus_elbo_value <- function(x, t, state, n = length(x)) {
  -n/2*log(2*pi*t) - (sum((x - state$mean)^2) + state$sumvar)/(2*t) - state$kl
}

.eb_initial <- function(x, t, mixsd, plan) {
  K <- length(mixsd)
  state <- list(pi = matrix(1/K, K, plan$J), alpha = mean(x), mixsd = mixsd)
  .q_step(swt_forward(x, plan$h, plan$g, plan$J), t, state, plan)
}

# Intercept, then em_steps x (q, prior weights), then a final q step. Every
# sub-step maximizes the Gaussian ELBO in its block.
.gaus_eb <- function(x, t, state, plan, mixsd, em_steps = 2L, callback = NULL) {
  if (is.null(state)) state <- .eb_initial(x, t, mixsd, plan)
  emit <- function(block) if (!is.null(callback)) callback(state, block)
  Z <- swt_forward(x, plan$h, plan$g, plan$J)
  alpha_new <- mean(x)
  state$mean <- state$mean + (alpha_new - state$alpha); state$alpha <- alpha_new
  emit("intercept")
  for (k in seq_len(em_steps)) {
    state <- .q_step(Z, t, state, plan); emit("coefficient_q")
    state$pi <- apply(state$rsum, 2L, function(r) .wmstep(r/plan$n))
    state$kl <- .kl_total(state, plan$J); emit("prior_weights")
  }
  state <- .q_step(Z, t, state, plan); emit("coefficient_q")
  state$gaussian_elbo <- .gaus_elbo_value(x, t, state)
  state
}

# Exact per-position Var b (banded recursion); optionally the within-shift and
# between-shift parts.
.eb_var <- function(state, plan, decompose = FALSE) {
  s <- iswt_second(state$Dm, state$Dv, plan$h, plan$g)
  out <- list(var = pmax(s$second - s$mean^2, 0))
  if (decompose) {
    w <- iswt_second(0*state$Dm, state$Dv, plan$h, plan$g)$second
    out$within <- w; out$between <- pmax(out$var - w, 0)
  }
  out
}
