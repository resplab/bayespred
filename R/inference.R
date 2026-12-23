# Generics and methods for bpm_likelihood() and bpm_posterior().
#
# bpm_likelihood() returns the data's likelihood contribution, independent of the
# prior -- the quantity to share in multi-centre / federated settings. By
# default it is the second-order expansion of the log-likelihood at the fitted
# coefficients, built from the score and curvature stored by bpm_fit(): no data
# and no second fit are needed, and it exists even when the MLE does not
# (separation). `refit = TRUE` restores the old route, an unpenalised refit.
#
# bpm_posterior() returns the bpm object stored on the fit, which contains the MAP
# estimate, Laplace-approximated covariance, and family.

# ----- generics ---------------------------------------------------------------

#' Extract the likelihood contribution from a model
#'
#' Returns the data's contribution to inference, independent of the prior:
#' the quantity to share in multi-centre or federated settings, where sites
#' contribute likelihood information to a later meta-analysis.
#'
#' By default (`refit = FALSE`) the likelihood is summarised by its
#' second-order expansion at the fitted coefficients \eqn{m}:
#' \deqn{\ell(\beta) \approx \ell(m) + g^\top(\beta - m)
#'   - \tfrac12 (\beta - m)^\top \Lambda (\beta - m),}
#' where \eqn{g} and \eqn{\Lambda} are the log-likelihood's own score and
#' curvature at \eqn{m} (for logistic regression \eqn{X^\top(y - \mu)} and
#' \eqn{X^\top W X}). Every term belongs to the likelihood, so the prior used
#' for the fit leaves no trace in the summary; it only chose the point at which
#' the expansion is taken. These quantities are computed by [bpm_fit()] at fit
#' time and stored on the object, so neither the data nor a second fit is
#' needed, and the summary exists even when the maximum-likelihood estimate
#' does not (separation). It is returned as a Gaussian with mean
#' \eqn{m + \Lambda^{-1} g} and covariance \eqn{\Lambda^{-1}}.
#'
#' With `refit = TRUE` the unpenalised (flat-prior) model is refitted and its
#' MLE and inverse observed information are returned instead. This needs the
#' data (the stored model frame, or `data`), and under separation it returns
#' non-finite or arbitrarily large estimates.
#'
#' For the flat prior the fitted coefficients are the MLE, so both routes
#' return the stored posterior.
#'
#' For a Cox fit, `time` is required and the unpenalised partial-likelihood fit
#' is packaged at that horizon; since only the flat prior is available for Cox, the
#' likelihood and the posterior coincide.
#'
#' @param object A model object (e.g. `bpm_fit`).
#' @param data Data frame of the development sample. Used only when the stored
#'   summary is unavailable (objects created by an older version) or when
#'   `refit = TRUE`, and then only if `object` was fitted with `model = FALSE`.
#' @param time Prediction horizon. Required for Cox fits, an error otherwise.
#' @param refit Logical. `FALSE` (default) summarises the likelihood at the
#'   fitted coefficients, from quantities stored at fit time. `TRUE` refits the
#'   unpenalised model and returns its MLE.
#' @param ... Must be empty. Anything passed here is an error rather than being
#'   silently ignored, so a stale or misspelled argument name cannot be mistaken
#'   for "no horizon supplied".
#' @return A named list with elements `coefficients` and `vcov` (the mean and
#'   covariance of the Gaussian summary; the MLE and inverse observed Fisher
#'   information when `refit = TRUE` or the prior is flat) and `family` (the
#'   family object, carrying the link function and its inverse). The `family`
#'   field is included so that recipients in a meta-analysis know the scale and
#'   link on which the coefficients are expressed. For a non-flat prior with
#'   `refit = FALSE` the list also carries the ingredients of the expansion:
#'   `at` (the fitted coefficients), `score` and `precision` (\eqn{g} and
#'   \eqn{\Lambda}). When \eqn{\Lambda} is singular -- a predictor that does not
#'   vary in the sample -- `coefficients` and `vcov` are `NULL` with a warning,
#'   and the summary is still available in this information form.
#' @seealso [bpm_posterior()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "log_f")
#' lik <- bpm_likelihood(fit)   # Gaussian summary of the likelihood alone
#' lik$coefficients
#' @export
bpm_likelihood <- function(object, ...) UseMethod("bpm_likelihood")

#' Extract the posterior from a model
#'
#' Returns the `bpm` object stored on a `bpm_fit` fit. The `bpm` object holds
#' the MAP estimate, Laplace-approximated posterior covariance, family, and the
#' model metadata needed for prediction (`terms`, `contrasts`, `xlevels`).
#' It is self-contained and can be saved and deployed with [predict.bpm()]
#' using base R only.
#'
#' For a Cox fit there is no posterior until a prediction horizon is chosen, so
#' `time` is required. The returned `bpm` has
#' \eqn{\hat\beta_+ = (\log \hat H_0(t), \hat\beta)} and the complementary
#' log-log link; the first coefficient is named `"(Intercept)"` so the object
#' behaves like any other `bpm` downstream. Its covariance combines the
#' martingale variability of Breslow's estimator with that induced by estimating
#' \eqn{\beta} (Tsiatis 1981; Lin 2007; Lopuhaä & Nane 2013).
#'
#' @param object A model object (e.g. `bpm_fit`).
#' @param time Prediction horizon. Required for Cox fits, an error otherwise.
#'   The same fit can be packaged at as many horizons as wanted.
#' @param ... Must be empty. Anything passed here is an error rather than being
#'   silently ignored, so a stale or misspelled argument name cannot be mistaken
#'   for "no horizon supplied".
#' @return A `bpm` object with elements `coefficients` (MAP), `vcov`
#'   (posterior covariance), `family`, `terms`, `contrasts`, and `xlevels`;
#'   for Cox fits also `time` and `H0`.
#' @seealso [bpm_likelihood()], [predict.bpm()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "log_f")
#' m <- bpm_posterior(fit)   # coefficients and covariance only
#' m
#' predict(m, newdata = d[1:5, ], method = "pm")
#' @export
bpm_posterior <- function(object, ...) UseMethod("bpm_posterior")

# ----- bpm_fit methods ---------------------------------------------------------

#' @rdname bpm_likelihood
#' @export
bpm_likelihood.bpm_fit <- function(object, data = NULL, time = NULL, refit = FALSE,
                              ...) {
  .no_dots(..., .fn = "bpm_likelihood")
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit))
    stop("`refit` must be TRUE or FALSE.", call. = FALSE)
  # Cox: only the flat prior is supported, so the partial likelihood and the posterior
  # coincide. Return the plain list this generic promises, not the bpm --
  # bpm_posterior() is the entry point when a deployable object is wanted.
  if (.is_cox(object) || .is_survreg(object)) {
    m <- bpm_posterior(object, time = time)
    if (is.null(time))
      return(list(coefficients = m$coefficients, vcov = m$vcov,
                  family = NULL, scale = "coefficients"))
    return(list(coefficients = m$coefficients, vcov = m$vcov,
                family = m$family, time = m$time, H0 = m$H0,
                scale = "risk"))
  }
  if (!is.null(time))
    stop("`time` applies only to survival fits.", call. = FALSE)

  post <- object$posterior

  # Flat prior: the fitted coefficients are the MLE, so likelihood == posterior
  # on either route.
  if (inherits(object$prior, "prior_flat"))
    return(list(coefficients = post$coefficients,
                vcov         = post$vcov,
                family       = post$family))

  if (isTRUE(refit)) {
    xy <- .bpm_fit_xy(object, data)
    flat_fit <- .fit_flat(xy$X, xy$y, post$family)
    return(list(
      coefficients = flat_fit$coefficients,
      vcov         = flat_fit$vcov,
      family       = post$family
    ))
  }

  # Default: the expansion at the fitted coefficients. Objects made before the
  # summary was stored at fit time get it computed now, at the same point --
  # still no second fit.
  s <- object$likelihood
  if (is.null(s)) {
    xy <- .bpm_fit_xy(object, data)
    s  <- .lik_summary_logit(xy$X, xy$y, post$coefficients)
  }
  .lik_from_summary(s, post$family)
}

# Design matrix and 0/1 response of a binomial bpm_fit, from the stored model
# frame or, failing that, from `data`.
.bpm_fit_xy <- function(object, data) {
  post <- object$posterior
  if (!is.null(object$model)) {
    X <- model.matrix(post$terms, object$model,
                      contrasts.arg = post$contrasts)
    y <- .as_binary01(model.response(object$model))
  } else if (!is.null(data)) {
    tt <- delete.response(post$terms)
    mf <- model.frame(tt, data, xlev = post$xlevels)
    X  <- model.matrix(tt, mf, contrasts.arg = post$contrasts)
    y  <- .as_binary01(data[[as.character(object$formula[[2L]])]])
  } else {
    stop(
      "No model frame stored on the object. ",
      "Either refit with `model = TRUE` or supply `data`.",
      call. = FALSE
    )
  }
  list(X = X, y = y)
}

# Score and curvature of the binomial-logit log-likelihood at `b` (the fitted
# coefficients). Aggregate p-vector / p x p quantities only; the data are not
# kept. Returns NULL when `b` has non-finite entries (an aliased column), in
# which case bpm_likelihood() falls back to the data, and fails there if absent.
.lik_summary_logit <- function(X, y, b) {
  b <- as.vector(b)
  if (any(!is.finite(b))) return(NULL)
  nm <- colnames(X)
  mu <- stats::plogis(as.vector(X %*% b))
  Lam <- crossprod(X, (mu * (1 - mu)) * X)
  Lam <- (Lam + t(Lam)) / 2
  dimnames(Lam) <- list(nm, nm)
  list(at        = stats::setNames(b, nm),
       score     = stats::setNames(as.vector(crossprod(X, y - mu)), nm),
       precision = Lam)
}

# Gaussian form of a stored summary: mean at + Lambda^-1 g, covariance
# Lambda^-1. A singular Lambda (a predictor constant in the sample) has no
# covariance form; the information form is still returned.
.lik_from_summary <- function(s, family) {
  V <- tryCatch(solve(s$precision), error = function(e) NULL)
  if (is.null(V)) {
    warning("The likelihood's information matrix is singular (a predictor ",
            "may not vary in this sample), so it has no mean/covariance form. ",
            "Use the information form: `at`, `score`, `precision`.",
            call. = FALSE)
    b <- NULL
  } else {
    V <- (V + t(V)) / 2
    b <- s$at + as.vector(V %*% s$score)
    names(b) <- names(s$at)
  }
  list(coefficients = b, vcov = V, family = family,
       at = s$at, score = s$score, precision = s$precision)
}

#' @rdname bpm_likelihood
#' @param prior For a `bpm` object: the prior it was fitted under, as a prior
#'   specification from [bpm_prior()]: flat, log-F or multivariate normal. The likelihood is then
#'   recovered from the coefficients and covariance alone -- no data -- which is
#'   what a coordinating hub does with the fitted model a site sends it: with
#'   \eqn{b} and \eqn{V} the fitted coefficients and covariance, the
#'   likelihood's score and curvature at \eqn{b} are minus the prior's,
#'   \eqn{g = -\nabla \log p(b)} and \eqn{\Lambda = V^{-1} - [-\nabla^2 \log
#'   p(b)]}. Exact for these priors; the ridge and Jeffreys priors cannot be removed
#'   without the data (use `bpm_likelihood()` on the `bpm_fit` at the site). `V`
#'   must be the model-based covariance of the fit under `prior`, not a robust
#'   one.
#' @export
bpm_likelihood.bpm <- function(object, prior, ...) {
  .no_dots(..., .fn = "bpm_likelihood")
  if (missing(prior))
    stop("Give the prior the model was fitted under, e.g. ",
         "bpm_likelihood(m, prior = bpm_prior(\"log_f\", m = 2)).", call. = FALSE)
  prior <- .as_prior(prior)
  if (!is.null(object$time))
    stop("Prior removal is not available for a survival model packaged at a ",
         "horizon.", call. = FALSE)
  b  <- object$coefficients
  V  <- object$vcov
  nm <- names(b)
  if (is.null(nm) || is.null(V) || any(!is.finite(b)) || any(!is.finite(V)))
    stop("`object` must carry finite, named coefficients and a covariance matrix.",
         call. = FALSE)
  if (inherits(prior, "prior_flat"))
    return(list(coefficients = b, vcov = V, family = object$family))

  if (inherits(prior, "prior_logf")) {
    # log-F(m, m) on each slope: log density (m/2) b - m log(1 + e^b)
    m   <- prior$m
    idx <- which(nm != "(Intercept)")
    p   <- stats::plogis(b[idx])
    D   <- matrix(0, length(b), length(b))
    D[cbind(idx, idx)] <- m * p * (1 - p)        # prior curvature
    g   <- numeric(length(b)); g[idx] <- m * (p - 0.5)   # = -prior score
  } else if (inherits(prior, "prior_mvnormal")) {
    miss  <- setdiff(nm, names(prior$mean))
    extra <- setdiff(names(prior$mean), nm)
    if (length(miss) || length(extra))
      stop("The multivariate normal prior does not match the model's coefficients.",
           call. = FALSE)
    D <- prior$precision[nm, nm, drop = FALSE]
    g <- as.vector(D %*% (b - prior$mean[nm]))
  } else {
    stop("The \"", prior$type, "\" prior cannot be removed from the fitted ",
         "model alone; use bpm_likelihood() on the bpm_fit, where the data are.",
         call. = FALSE)
  }
  Lam <- solve(V) - D
  Lam <- (Lam + t(Lam)) / 2
  dimnames(Lam) <- list(nm, nm)
  ev <- eigen(Lam, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0)
    stop("The recovered likelihood precision is not positive definite ",
         "(smallest eigenvalue ", signif(min(ev), 3), "). Was `vcov` the ",
         "model-based covariance of a fit under this prior?", call. = FALSE)
  .lik_from_summary(list(at = b, score = stats::setNames(g, nm), precision = Lam),
                    object$family)
}

#' @rdname bpm_posterior
#' @export
bpm_posterior.bpm_fit <- function(object, time = NULL, ...) {
  .no_dots(..., .fn = "bpm_posterior", .hint = " Did you mean `time`?")
  # No horizon: the coefficient vector on its own is a legitimate summary, but
  # it carries no baseline, so it can only produce a linear predictor.
  if (.is_cox(object))
    return(if (is.null(time)) .cox_lp(object$cox)
           else .cox_posterior(object$cox, time))
  if (.is_survreg(object))
    return(if (is.null(time)) .survreg_lp(object$survreg)
           else .survreg_augment(object$survreg, time))

  if (!is.null(time))
    stop("`time` applies only to survival fits.", call. = FALSE)
  object$posterior
}
