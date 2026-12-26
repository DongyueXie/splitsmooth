# splitsmooth

Poisson smoothing by Gaussian splitting with a non-decimated wavelet empirical
Bayes prior:

    Y_i | mu_i ~ Poisson(s_i exp(mu_i)),   mu_i | b_i ~ N(b_i, sigma2),   b ~ NDWT EB prior

`sigma2` is a log-scale overdispersion parameter.

## Install

Install from GitHub (requires a C++ compiler; on Windows, [Rtools](https://cran.r-project.org/bin/windows/Rtools/)):

```r
# install.packages("remotes")
remotes::install_github("DongyueXie/splitsmooth")
```

## Use

    library(splitsmooth)
    fit <- split_smooth(y)                          # Haar, split-ELBO sigma2 update
    fit <- split_smooth(y, wavelet = "sym8")        # smooth signals
    fit <- split_smooth(y, exposure = libsize)      # known rate multipliers
    fit$fitted; fit$sigma2; fit$var_log

Wavelet: Haar (default) for stepwise, piecewise-constant signals; Sym8 for smooth
signals. Defaults: `sigma2 = "split"`, tolerance 1e-5, at most 100 sweeps,
SQUAREM acceleration.

## Comparison interface

    smoother_methods()
    # "split_haar_split" "split_haar_collapsed" "split_sym8_split" "split_sym8_collapsed"
    # "smash" "vst" "lik_exp" "two_step" "nb_gam" "adaptive_nb_gam"
    res <- fit_smoother(y, "adaptive_nb_gam")       # common output schema, errors caught

The competitors need the suggested packages smashr, ashr and mgcv.
