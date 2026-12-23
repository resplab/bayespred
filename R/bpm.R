#' Fit a Bayesian prediction model
#'
#' Fits a regression-based prediction model, with the outcome model set by
#' `family`, under one of five priors, and returns a self-contained `bpm_fit`
#' object. All priors are currently implemented for logistic regression
#' (`family = "binomial"`); the survival families are experimental and accept
#' only the flat prior, and further families are planned. The deployable `bpm`
#' posterior (coefficients, covariance, link) is stored as `$posterior` and can
#' be extracted with [bpm_posterior()]. Both `bpm_fit` and `bpm` objects accept
#' [predict()]; the latter always requires `newdata`.
#'
#' @param formula A model formula, as in [stats::glm()] but without `offset()`.
#' @param data A data frame containing the variables in `formula`.
#' @param family Required, and the single axis naming the model. Either the
#'   string `"binomial"` (equivalently `binomial(link = "logit")`) for a binary
#'   outcome, or one of `"cox"`, `"exponential"`, `"weibull"`, `"lognormal"`,
#'   `"loglogistic"` for a `Surv()` response. It is checked against the
#'   response type, so a mismatch is an error rather than a silent default.
#'   The survival families are experimental and currently accept only the flat
#'   prior.
#' @param prior A prior from [bpm_prior()], such as
#'   `bpm_prior("log_f", m = 2)`, or a string, such as `"jeffreys"` or `"log_f(2)"`. The
#'   default is the Bayesian ridge prior, whose
#'   strength is estimated from the data and does not depend on the scale of
#'   the predictors. The survival families currently require `prior = "flat"`.
#' @param model Logical. If `TRUE` (default), store the model frame on the
#'   returned object (used by `predict()` when `newdata` is absent). With
#'   `model = FALSE` the fit holds no individual-level data. For a Cox fit this
#'   means `time` must be given, because the baseline hazard can then only be
#'   kept at horizons fixed at fit time.
#' @param time Optional vector of prediction horizons, for survival families.
#'   For `"cox"` the posterior is packaged at each horizon now and stored on the
#'   fit; it is required when `model = FALSE`. Parametric families need no data
#'   to package any horizon, so for them `time` is only validated.
#' @param ... Passed to `survival::coxph()` or `survival::survreg()` for a survival
#'   family. An error for a binary outcome.
#'
#' @return An object of class `"bpm_fit"` with components:
#' \describe{
#'   \item{`posterior`}{A `bpm` object (see [bpm_posterior()]) containing the
#'     deployable posterior: `coefficients` (MAP estimate), `vcov`
#'     (Laplace-approximated posterior covariance), `family`, `terms`,
#'     `contrasts`, and `xlevels`. This is everything needed for prediction
#'     with base R only.}
#'   \item{`prior`}{The prior specification object.}
#'   \item{`formula`}{The model formula.}
#'   \item{`call`}{The matched call.}
#'   \item{`model`}{The model frame (if `model = TRUE`).}
#'   \item{`fit_method`}{Internal tag identifying the fitting backend.}
#'   \item{`prior_fitted`}{For the ridge prior: the prior actually used -- `lambda`
#'     (the REML-estimated penalty), the predictors' `center` and `scale`, and
#'     `precision`, the implied independent normal prior precision of each
#'     original-scale coefficient (0 for the unpenalised intercept). `NULL` for
#'     other priors.}
#'   \item{`likelihood`}{The log-likelihood's score and curvature at the
#'     fitted coefficients (aggregate quantities only), from which
#'     [bpm_likelihood()] builds the data's likelihood contribution without the
#'     data or a refit.}
#' }
#'
#' @seealso [predict.bpm_fit()], [predict.bpm()], [bpm_posterior()],
#'   [bpm_prior()]
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(200), y = rbinom(200, 1, 0.3))
#' fit <- bpm_fit(y ~ x, data = d, family = "binomial", prior = "log_f")
#' predict(fit, data.frame(x = 0.5))
#'
#' # Extract the deployable posterior and predict from it
#' post <- bpm_posterior(fit)
#' predict(post, data.frame(x = 0.5))
#'
#' @export
bpm_fit <- function(formula, data, family,
                prior  = bpm_prior("ridge"),
                model  = TRUE,
                time   = NULL,
                ...) {
  cl <- match.call()

  if (missing(family))
    stop("`family` is required. Use \"binomial\" for a binary outcome, or one ",
         "of ", paste0("\"", setdiff(BPM_FAMILIES, "binomial"), "\"",
                       collapse = ", "), " for a Surv() response.",
         call. = FALSE)

  if (!is.logical(model) || length(model) != 1L || is.na(model))
    stop("`model` must be TRUE or FALSE. The settings of a prior go in ",
         "bpm_prior(), e.g. prior = bpm_prior(\"log_f\", m = 5).", call. = FALSE)

  prior <- .as_prior(prior)

  mf        <- model.frame(formula, data = data, na.action = na.omit)
  y         <- model.response(mf)
  if (!is.null(stats::model.offset(mf)))
    stop("bpm_fit() does not support an offset().", call. = FALSE)

  fam <- .resolve_family(family, y)
  if (!is.null(time)) time <- .check_horizons(time)
  if (identical(fam$kind, "cox"))
    return(.bpm_fit_cox(formula, data, prior, model, cl, time = time, ...))
  if (identical(fam$kind, "survreg"))
    return(.bpm_fit_survreg(formula, data, prior, model, cl, fam$dist, ...))
  if (!is.null(time))
    stop("`time` applies only to survival fits.", call. = FALSE)
  .no_dots(..., .fn = "bpm_fit")
  family <- fam$family
  y      <- .as_binary01(y)

  terms_obj <- attr(mf, "terms")
  X         <- model.matrix(terms_obj, mf)
  contrasts <- attr(X, "contrasts")
  xlevels   <- .get_xlevels(terms_obj, mf)

  fit_result <- switch(class(prior)[1L],
    prior_flat     = .fit_flat(X, y, family),
    prior_jeffreys = .fit_jeffreys(X, y, family),
    prior_logf     = .fit_logf(X, y, prior$m, family),
    prior_ridge    = .fit_ridge(X, y, family),
    prior_mvnormal = .fit_mvnormal(X, y, prior, family),
    stop("Unknown prior class: ", class(prior)[1L])
  )

  if (!fit_result$converged)
    warning("Model did not converge.", call. = FALSE)

  post <- structure(
    list(
      coefficients = fit_result$coefficients,
      vcov         = fit_result$vcov,
      family       = .clean_family(family),
      terms        = .strip_env(terms_obj),
      contrasts    = contrasts,
      xlevels      = xlevels
    ),
    class = "bpm"
  )

  structure(
    list(
      posterior  = post,
      prior      = prior,
      formula    = .strip_env(formula),
      call       = cl,
      model      = if (isTRUE(model)) mf else NULL,
      fit_method = fit_result$fit_method,
      # Ridge: the prior actually used (estimated penalty, scales, and the
      # implied per-coefficient precision on the original scale); NULL otherwise
      prior_fitted = fit_result$prior_fitted,
      # The likelihood's own score and curvature at the fitted coefficients,
      # taken now while the data are at hand, so bpm_likelihood() needs neither the
      # data nor a second (unpenalised) fit. Aggregate p x p quantities only.
      likelihood = .lik_summary_logit(X, y, fit_result$coefficients)
    ),
    class = "bpm_fit"
  )
}
