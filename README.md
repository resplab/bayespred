
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bayespred

<!-- badges: start -->

<!-- badges: end -->

`bayespred` implements the pragmatic Bayesian workflow for clinical
prediction modelling described in Sadatsafavi & Riley (2026). It fits
logistic regression under four shrinkage priors (flat, Jeffreys, log-F,
and Gaussian) and produces self-contained model objects whose
`predict()` method requires only base R at deployment time.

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

# Fit under log-F(2) prior (default)
fit <- bpm_fit(low ~ age + lwt + race + smoke + ht + ui,
              data = birthwt, family = "binomial", prior = log_f(m = 2))

# New patient
new_pt <- data.frame(age = 26, lwt = 130, race = "white",
                     smoke = 1, ht = 0, ui = 0)

# The predict() by default returns the posterior mean (using an accurate quadrature method)
predict(fit, new_pt)
#> [1] 0.2609625

# With 95% credible interval
predict(fit, new_pt, interval = 0.95)
#>         fit       lwr       upr     se.fit
#> 1 0.2609625 0.1589037 0.3869806 0.05872098

# One can request the plug-in estimate (based on [penalised] maximum likelihood)
predict(fit, new_pt, method="pe") # pe stand for plug-in estimate
#> [1] 0.2566956

# Compare all four priors
priors <- list(flat = flat(), jeffreys = jeffreys(),
               logf = log_f(m = 2), ridge = bayes_ridge())
sapply(priors, function(p) {
  predict(bpm_fit(low ~ age + lwt + race + smoke + ht + ui,
                 data = birthwt, family = "binomial", prior = p), new_pt)
})
#>      flat  jeffreys      logf     ridge 
#> 0.2493921 0.2581651 0.2609625 0.2691777
```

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
#>  0.44166694 -0.01964942 -0.01408264  1.04757038  0.73220886  0.87796693 
#>          ht          ui 
#>  1.46541491  0.77642055
predict(proj, new_pt)
#> [1] 0.2646391

# Custom projection: reduce to key predictors
proj_simple <- bpm_project(fit, formula = ~ lwt + smoke + ht, data = birthwt)
coef(proj_simple)
#> (Intercept)         lwt       smoke          ht 
#>  0.89934145 -0.01592837  0.61634742  1.45267647
predict(proj_simple, new_pt)
#> [1] 0.3647052

# Linear probability model — useful for nomograms
proj_linear <- bpm_project(fit, family = gaussian(link = "identity"))
#> Warning in .kl_bits(pm, q_fitted): NaNs produced
#> Warning in .kl_bits(p, m): NaNs produced
#> Warning in .kl_bits(q, m): NaNs produced
#> Warning: 5 observation(s) produced non-finite divergence values (projected
#> probabilities outside (0, 1)); set to NA.
coef(proj_linear)
#>  (Intercept)          age          lwt    raceblack    raceother        smoke 
#>  0.525533260 -0.002728914 -0.002519028  0.194795287  0.130626182  0.164639873 
#>           ht           ui 
#>  0.300494477  0.168657474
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
#> [1] 0.2609625
```

## Reference

Sadatsafavi M, Riley RD (2026). Progression to the mean: A practical
Bayesian workflow for the development and deployment of clinical
prediction models *\[<https://arxiv.org/abs/2605.19163>\]*.
