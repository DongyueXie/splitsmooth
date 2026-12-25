\name{split_smooth}
\alias{split_smooth}
\alias{print.split_smooth}
\alias{fitted.split_smooth}
\title{Smooth Poisson counts by Gaussian splitting with a wavelet EB prior}
\description{
Fits the model
\deqn{Y_i \mid \mu_i \sim \mathrm{Poisson}(s_i e^{\mu_i}),\qquad \mu_i \mid b_i \sim N(b_i, \sigma^2),}{Y_i | mu_i ~ Poisson(s_i exp(mu_i)), mu_i | b_i ~ N(b_i, sigma2),}
where \eqn{b} has a non-decimated (cycle-spinning) wavelet empirical Bayes
prior: a scale mixture of normals for the wavelet coefficients at each
resolution, with mixture weights estimated from the data, averaged over all
circular shifts. \eqn{\sigma^2}{sigma2} is an overdispersion parameter on the
log scale. Inference is variational (splitting): each sweep updates the local
Gaussian posteriors \eqn{q(\mu_i)}{q(mu_i)}, then the Gaussian wavelet EB
smoother for \eqn{q(b)} and the prior weights, then \eqn{\sigma^2}{sigma2}.
}
\usage{
split_smooth(y, exposure = 1, wavelet = c("haar", "sym8"),
             sigma2 = c("split", "collapsed"), sigma2_init = 0.5,
             tol = 1e-5, tol_sigma2 = 1e-5, maxiter = 100L,
             accel = c("squarem", "none"), threads = 1L, control = list())
}
\arguments{
\item{y}{Vector of nonnegative counts. \code{NA} marks an unobserved position.}
\item{exposure}{Known rate multipliers \eqn{s_i} (library size, bin width,
  ...): a scalar or a vector of the same length as \code{y}. Default 1.}
\item{wavelet}{\code{"haar"} (default) or \code{"sym8"}; see Details.}
\item{sigma2}{\code{"split"} (default), \code{"collapsed"}, or a positive
  number to hold \eqn{\sigma^2}{sigma2} fixed.}
\item{sigma2_init}{Initial \eqn{\sigma^2}{sigma2}.}
\item{tol}{Relative ELBO tolerance.}
\item{tol_sigma2}{Relative \eqn{\sigma^2}{sigma2} tolerance (collapsed update only).}
\item{maxiter}{Maximum number of sweeps.}
\item{accel}{\code{"squarem"} (default) or \code{"none"}.}
\item{threads}{Number of OpenMP threads for this fit (default 1). Useful for a
  single large fit; for many fits, parallelize over fits instead.}
\item{control}{List of rarely changed settings: \code{mixsd} (prior scale
  grid, default \code{c(0, 2^(-5:5))}), \code{em_steps} (prior-weight updates
  per smoother call, default 2), \code{sigma2_min} (default 1e-10),
  \code{audit} (check that no block decreases the ELBO, default \code{TRUE}),
  \code{trace} (record \eqn{\sigma^2}{sigma2} and the ELBO per step, default
  \code{FALSE}), \code{decompose} (also return the within- and between-shift
  parts of the posterior variance, default \code{FALSE}),
  \code{collapsed_bound} (compute the collapsed bound at the end, default
  \code{TRUE}), \code{keep_state} (return the internal state, default
  \code{FALSE}).}
}
\details{
\strong{Choosing the wavelet.} Use \code{wavelet = "haar"} (the default) for
piecewise-constant, stepwise signals, such as blocks or domains with sharp
edges, and \code{wavelet = "sym8"} (Daubechies least-asymmetric, 8 vanishing
moments) for smooth signals. Haar is also somewhat faster.

\strong{The sigma2 update.} \code{"split"} (default) maximizes the ELBO over
\eqn{\sigma^2}{sigma2}, so every step of the fit increases the ELBO, though its
\eqn{\sigma^2}{sigma2} tends to be inflated at low counts. \code{"collapsed"}
updates \eqn{\sigma^2}{sigma2} by the collapsed rule
\eqn{\sigma^2 \leftarrow n^{-1}\sum_i [(a_i - m_i)^2 + v_i + (1 - v_i/\sigma^2)^2 \mathrm{Var}_q b_i]}{sigma2 <- mean((a - m)^2 + v + (1 - v/sigma2)^2 Var_q b)},
where \eqn{a_i, v_i} are the mean and variance of \eqn{q(\mu_i)}{q(mu_i)} and
\eqn{m_i = E_q b_i}. It uses the exact pointwise posterior variance of
\eqn{b} and tracks the overdispersion well; this step does not itself
maximize the ELBO. A number holds \eqn{\sigma^2}{sigma2} fixed at that value.

\strong{Sequence length and missing data.} Any length \eqn{n \ge 4}{n >= 4} is
accepted. When \eqn{n} is not a power of two the data are padded to the next
power of two with unobserved positions (split equally between the two ends),
which add no likelihood term; they are dropped from the output. Counts that
are \code{NA}, or have exposure 0, are treated as unobserved in the same way.
Observed counts are never reflected or duplicated. The transform is periodic,
so the two ends of the sequence are linked through the unobserved stretch
(if any).

\strong{Convergence.} A sweep is one pass of the three updates. The fit stops
when the relative change of the ELBO is at most \code{tol}; with the collapsed
update it also stops when the relative change of \eqn{\sigma^2}{sigma2} is at
most \code{tol_sigma2}, whichever comes first. \code{maxiter} counts sweeps,
including the extra sweep of each SQUAREM step. With \code{accel = "squarem"},
an extrapolated step of \eqn{(E_q b, \log\sigma^2, \log\pi)}{(E b, log sigma2, log pi)}
is kept only if its ELBO is at least that of the plain two-sweep path.

Cost per sweep is \eqn{O(n L \log n)}{O(n L log n)} with filter length
\eqn{L}; no \eqn{n \times n}{n x n} matrix is formed.
}
\value{
An object of class \code{"split_smooth"}, a list with
\item{fitted}{The smoothed intensity \eqn{\exp(E_q b_i)}{exp(E b_i)}, per unit exposure.}
\item{mean_log, var_log}{\eqn{E_q b_i} and the posterior variance of \eqn{b_i}.}
\item{mu_mean, mu_var}{Mean and variance of \eqn{q(\mu_i)}{q(mu_i)}.}
\item{sigma2}{Estimated (or fixed) \eqn{\sigma^2}{sigma2}.}
\item{elbo, collapsed_bound}{Final ELBO and collapsed bound.}
\item{converged, iterations}{Convergence flag and number of sweeps.}
\item{prior}{Mixture weights by resolution (\code{weights}, K x J) and the
  scale grid (\code{mixsd}).}
\item{n, n_unobserved, index}{Data length, number of unobserved positions in
  the padded field (padding plus missing), and the data positions within it.}
\item{squarem, worst_relative_drop, runtime, settings, call}{Diagnostics.}
}
\examples{
set.seed(1)
n <- 1000
b <- log(5) * (seq_len(n) > 300 & seq_len(n) < 600) + log(2)
y <- rpois(n, exp(b + rnorm(n, 0, 0.3)))
fit <- split_smooth(y)
fit
plot(fit, y)
}
