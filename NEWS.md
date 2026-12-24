# bayespred 0.2.0

* Merges the development version (previously `bayespred.dev`).
* Breaking changes:
  * Functions are renamed to snake_case with a `bpm_` prefix: `bpmfit()` is
    now `bpm_fit()`, `bpmcheck()` is `bpm_check()`, and `bpmproject()` is
    `bpm_project()`. Their classes follow (`bpm_fit`, `bpm_check`,
    `bpm_proj_pm`). There are no aliases for the old names.
  * `posterior()` is now `bpm_posterior()`, and `likelihood()` is
    `bpm_likelihood()`; other packages export the short names.
  * Priors are made with `bpm_prior()`: `flat()`, `jeffreys()`, `log_f(m = 2)` and
    `bridge()` are now `bpm_prior("flat")`, `bpm_prior("jeffreys")`,
    `bpm_prior("log_f", m = 2)` and `bpm_prior("ridge")`.
  * `bpm_fit()` now requires `family`; priors can also be given as strings,
    such as `"ridge"` or `"log_f(2)"`.
  * The default prior is now `"ridge"` (was log-F with `m = 2`): its
    strength is learned from the data, it does not depend on the scale of
    the predictors, and it extends to other model families.
* `bpm_project(type = "pe")` projects the risk at the point estimate. `predict()` has
  `approx`, for a closed formula for the posterior mean: `approx = "mackay"` is the same as
  `method = "pm_mackay"`, which stays valid.
* New: `bpm()` constructor for coefficients-only deployable objects, and
  `bpm_check()` to test compatibility between a model and new data.
* New: Cox proportional hazards and parametric survival models (flat prior),
  with predictions at a stated time horizon.
* Fix: the log-F covariance is now the Laplace covariance at the converged
  mode (previously evaluated one IRLS step before convergence).
* Fix: `predict()` matches the coefficients given to `bpm()` to the predictors by name. Coefficients
  in another order than the formula gave wrong risks without a message.
* Fix: `bpm()` refuses terms such as `ns(x, 3)`, `poly(x, 2)` and `scale(x)` without their constants.
  They were worked out again from the new data, which gave wrong risks without a message.
* Fix: a predictor that was TRUE/FALSE in development can be 0/1 in new data, and the reverse.
* Fix: predictions with a predictor stored as text (rather than a factor)
  could be wrong, or fail for a single patient. Its categories are now kept
  with the model, and an unseen category is an error.
* Fix: predictions from `bpm_project()` with a spline, `poly()` or `scale()` in
  its `formula` depended on who else was in the new data. Self-projection was
  not affected.
* Fix: the ridge prior gave wrong coefficients for a formula without an
  intercept.
* `bpm_fit()` now stops where it silently ignored what it was given: an `offset()`
  in the formula, and unknown arguments such as `weights`. Collinear predictors
  under the flat and Jeffreys priors give a clear error.
* Fix: a predictor that was a number in the development data but a factor or text in
  the new data gave wrong predictions. It is now an error.
* Fix: `bpm_fit()` failed for a long term in the formula, and `predict()` gave a
  false warning if the outcome was a factor.
* Fix: Cox models with `ties = "efron"` had too low risks, as the baseline hazard ignored
  the method for ties.
* Fix: `print()` no longer shows "Prior: Prior:", and `bpm_project()` objects
  show the user's call.

* New prior `bpm_prior("mvnormal", mean, cov)`: a full-covariance Gaussian prior on all
  coefficients, intercept included, matched to the design-matrix columns by
  name; `mean` may also be a `bpm` object. Intended for evidence carried over
  from other populations (e.g. a hub's posterior predictive for a new
  population). Fitted by penalised IRLS (posterior mode, Laplace covariance; no
  sampling); finite under separation. Logistic models only for now.

* `bpm_likelihood()` no longer refits an unpenalised model by default. For a
  non-flat prior it now returns the second-order expansion of the
  log-likelihood at the fitted coefficients, built from the score and
  curvature that `bpm_fit()` stores at fit time (new `likelihood` component).
  The prior leaves no trace in the result, no data or second fit is needed (so
  it works with `model = FALSE`), and it exists under separation, where the
  MLE does not. The list also carries the information form (`at`, `score`,
  `precision`); when the information matrix is singular, `coefficients` and
  `vcov` are `NULL` with a warning.
* `bpm_likelihood(refit = TRUE)` restores the previous behaviour: an unpenalised
  refit returning the MLE and inverse observed information.
* Logistic regression with the Jeffreys prior is now right when a category has only events, or
  none. The fit could run off there, with a coefficient of 1e13 and risks off by up to 0.25. It
  gave the warning "Model did not converge".

# bayespred 0.1.0

* Initial release (GitHub).
* Fits logistic regression under four shrinkage priors: flat, Jeffreys,
  log-F(m), and Bayesian Ridge.
* Posterior mean prediction via 30-point Gauss-Hermite quadrature,
  MacKay approximation, and plug-in estimate.
* `bpmproj_pm()` for PM projection onto a simplified deployable model.
* `likelihood()` and `posterior()` for federated / multi-centre inference.
