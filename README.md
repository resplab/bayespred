
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bayespred

<!-- badges: start -->

<!-- badges: end -->

`bayespred` implements the pragmatic Bayesian workflow for clinical
prediction modelling described in Sadatsafavi & Riley (2026). It fits
logistic regression under a ridge (default), log-F, Jeffreys, flat or
multivariate normal prior, and produces self-contained model objects
whose `predict()` method requires only base R at deployment time.

## Installation

``` r
# Install dependencies
install.packages(c("mgcv", "brglm2"))

# Install from GitHub
# install.packages("pak")
pak::pak("resplab/bayespred")
```

## Quick start

``` r
library(bayespred)

# Low birth weight study (Hosmer & Lemeshow 1989), shipped with R via MASS
data(birthwt, package = "MASS")
birthwt$race <- factor(birthwt$race, levels = 1:3,
                       labels = c("white", "black", "other"))

# The default prior is "ridge", which learns from the data how much to shrink.
# For another, give its name: prior = "jeffreys", or prior = "log_f(2)"
fit <- bpm_fit(low ~ age + lwt + race + smoke + ht + ui,
               data = birthwt, family = "binomial")
fit
#> Bayesian Prediction Model (bpm_fit)
#> 
#> Call:
#> bpm_fit(formula = low ~ age + lwt + race + smoke + ht + ui, data = birthwt, 
#>     family = "binomial")
#> 
#> Prior: Bayesian Ridge (mgcv REML) 
#> Fit method: mgcv_ridge 
#> n = 189 observations, 59 events (31.2%)
#> 
#> Coefficients:
#> (Intercept)         age         lwt   raceblack   raceother       smoke 
#>      0.3013     -0.0207     -0.0115      0.8339      0.5682      0.7125 
#>          ht          ui 
#>      1.3803      0.7335

# New patient
new_pt <- data.frame(age = 26, lwt = 130, race = "white",
                     smoke = 1, ht = 0, ui = 0)

# By default, predict() returns the posterior mean of the risk
predict(fit, new_pt)
#> [1] 0.2691777

# With 95% credible interval
predict(fit, new_pt, interval = 0.95)
#>         fit       lwr       upr     se.fit
#> 1 0.2691777 0.1692211 0.3904904 0.05699005

# The usual plug-in prediction, at the point estimate of the coefficients
predict(fit, new_pt, method = "pe")
#> [1] 0.2653773
```

See `?bpm_prior` for the priors and their settings.

## PM projection

`bpm_project()` regresses the posterior-mean soft labels onto a design
matrix, producing a standalone deployable model that approximates the
posterior mean. All three aspects default to the main fit but can be
overridden: `formula` (predictor set), `family` (link function), and
`data` (can be the development sample, local site data, or any external
dataset).

``` r
# Self-projection: same predictors as the main model
proj <- bpm_project(fit)
coef(proj)
#> (Intercept)         age         lwt   raceblack   raceother       smoke 
#>  0.22522275 -0.01948433 -0.01065574  0.80803305  0.54476118  0.68474091 
#>          ht          ui 
#>  1.31549007  0.71658618
predict(proj, new_pt)
#> [1] 0.2725199

# Custom projection: reduce to key predictors
proj_simple <- bpm_project(fit, formula = ~ lwt + smoke + ht, data = birthwt)
coef(proj_simple)
#> (Intercept)         lwt       smoke          ht 
#>  0.51885451 -0.01243261  0.50920404  1.30619272
predict(proj_simple, new_pt)
#> [1] 0.3570525

# Linear probability model — useful for nomograms
proj_linear <- bpm_project(fit, family = gaussian(link = "identity"))
#> Warning in .kl_bits(pm, q_fitted): NaNs produced
#> Warning in .kl_bits(q, m): NaNs produced
#> Warning: 1 observation(s) produced non-finite divergence values (projected
#> probabilities outside (0, 1)); set to NA.
coef(proj_linear)
#>  (Intercept)          age          lwt    raceblack    raceother        smoke 
#>  0.497928937 -0.003124828 -0.002001280  0.155735990  0.101724157  0.133672728 
#>           ht           ui 
#>  0.281501720  0.159168284
```

The object returned by `bpm_project()` is fully self-contained and
requires only base R at deployment time.

## Full posterior

`bpm_posterior()` returns a `bpm` object that contains the MAP estimate,
Laplace-approximated covariance, and link function. A `bpm` object is
self-contained and can be used with `predict()` directly.

``` r
post <- bpm_posterior(fit)     # bpm object: MAP + posterior covariance + link

# predict() works directly on the bpm object for a new patient
predict(post, new_pt)
#> [1] 0.2691777
```

## Reference

Sadatsafavi M, Riley RD (2026). Progression to the mean: A practical
Bayesian workflow for the development and deployment of clinical
prediction models *\[<https://arxiv.org/abs/2605.19163>\]*.
