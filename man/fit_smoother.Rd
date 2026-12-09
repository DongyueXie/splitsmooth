\name{fit_smoother}
\alias{fit_smoother}
\alias{smoother_methods}
\alias{vst_setup_seconds}
\title{Fit any method of the comparison study through one interface}
\description{
Fits one of the four splitting methods or one of six competitor smoothers and
returns a common schema: the structural intensity per unit exposure, status,
and timing. Errors are caught and reported, never turned into finite output.
}
\usage{
fit_smoother(y, method, exposure = 1, ...)
smoother_methods()
vst_setup_seconds()
}
\arguments{
\item{y}{Vector of counts.}
\item{method}{One of \code{smoother_methods()}:
  \code{"split_haar_split"}, \code{"split_haar_collapsed"},
  \code{"split_sym8_split"}, \code{"split_sym8_collapsed"} (\code{\link{split_smooth}}
  with that wavelet and \eqn{\sigma^2}{sigma2} update);
  \code{"smash"} (\code{smashr::smash.poiss});
  \code{"vst"} (square-root transform, Gaussian SMASH with homogeneous noise,
  and the inverse of \eqn{E\sqrt{Y+3/8}}{E sqrt(Y + 3/8)} under the Poisson model);
  \code{"lik_exp"} (likelihood expansion at the log counts with Poisson-ASH
  values for zeros, heteroskedastic Gaussian SMASH, two nonnegative nugget
  updates); \code{"two_step"} (SMASH-Poisson on the log scale, then
  heteroskedastic Gaussian SMASH); \code{"nb_gam"} and \code{"adaptive_nb_gam"}
  (\code{mgcv} negative-binomial GAM, REML, P-spline or adaptive basis, basis
  size doubled from \code{min(100, n/4)} up to \code{min(400, n/2)} while the
  basis check flags it; output is the NB latent-rate geometric mean).}
\item{exposure}{Rate multipliers; the SMASH-based methods except
  \code{"lik_exp"} need a constant exposure.}
\item{...}{Passed to \code{split_smooth} for the splitting methods, or
  \code{seed} (default 1) for the basis check of the GAMs.}
}
\value{
A list with \code{fitted} (nonnegative structural intensity per unit exposure;
finite negative values are set to 0 and their fraction is reported in
\code{negative_fraction}), \code{status} (\code{"ok"} or \code{"error"} with
\code{error}), \code{method}, \code{seconds}, \code{cpu_seconds}, and
method-specific fields (for example \code{sigma2}, \code{converged},
\code{iterations}, \code{theta}). \code{vst_setup_seconds()} returns the
one-off cost of building the VST inverse table in this session.
}
\details{
The SMASH-based competitors handle a length that is not a power of two by
their native reflection; the splitting methods pad with unobserved positions
instead. The competitors need the suggested packages \code{smashr},
\code{ashr} and \code{mgcv}.
}
