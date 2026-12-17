# ---- bpm methods -------------------------------------------------------------

#' Print a bpm posterior object
#'
#' Shows the family/link, a coefficient table with posterior standard errors,
#' and a note that the full covariance matrix is available via `summary()`.
#'
#' @param x A `bpm` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' m <- posterior(bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2)))
#' print(m)
#' @export
print.bpm <- function(x, ...) {
  cat("Bayesian Prediction Model posterior (bpm)\n")
  cat("Family:", x$family$family, "/", x$family$link, "\n\n")
  cat("Coefficients:\n")
  print(round(x$coefficients, 4))
  cat("\nPosterior covariance matrix:\n")
  print(round(x$vcov, 6))
  invisible(x)
}

#' Print a horizon-free Cox bpm
#'
#' @param x A `bpm_lp` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' library(survival)
#' fit <- bpmfit(Surv(time, status) ~ age + sex, data = lung, family = "cox", prior = flat())
#' print(posterior(fit))   # no time horizon: coefficients only
#' @export
print.bpm_lp <- function(x, ...) {
  cat("Bayesian Prediction Model posterior (bpm), coefficients only\n")
  cat("No baseline hazard: predictions are limited to the linear predictor.\n")
  cat("Supply a horizon -- posterior(fit, time = ...) -- for absolute risk.\n\n")
  cat("Coefficients:\n")
  print(round(x$coefficients, 4))
  cat("\nCovariance matrix:\n")
  print(round(x$vcov, 6))
  invisible(x)
}

#' Summarise a bpm posterior object
#'
#' Returns a structured summary of the `bpm` object for programmatic access.
#' Printing produces the same output as [print.bpm()].
#'
#' @param object A `bpm` object.
#' @param ... Ignored.
#' @return An object of class `"summary.bpm"` with elements `family`,
#'   `coefficients` (table with Estimate and Std. Error), and `vcov`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' m <- posterior(bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2)))
#' summary(m)
#' @export
summary.bpm <- function(object, ...) {
  se  <- sqrt(diag(object$vcov))
  tab <- cbind(Estimate = object$coefficients, `Std. Error` = se)
  structure(
    list(
      family       = object$family,
      coefficients = tab,
      vcov         = object$vcov
    ),
    class = "summary.bpm"
  )
}

#' @export
print.summary.bpm <- function(x, ...) {
  cat("Bayesian Prediction Model posterior (bpm)\n")
  cat("Family:", x$family$family, "/", x$family$link, "\n\n")
  cat("Coefficients:\n")
  print(round(x$coefficients, 4))
  cat("\nPosterior covariance matrix:\n")
  print(round(x$vcov, 6))
  invisible(x)
}

#' Extract coefficients from a bpm object
#' @param object A `bpm` object.
#' @param ... Ignored.
#' @return A named numeric vector of coefficients.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' m <- posterior(bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2)))
#' coef(m)
#' @export
coef.bpm <- function(object, ...) object$coefficients

#' Extract the posterior covariance matrix from a bpm object
#' @param object A `bpm` object.
#' @param ... Ignored.
#' @return The covariance matrix of the coefficients.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' m <- posterior(bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2)))
#' vcov(m)
#' @export
vcov.bpm <- function(object, ...) object$vcov

# ---- bpmfit methods ----------------------------------------------------------

# Horizon-free parameters of a bpmfit: the bpm posterior for a GLM fit, or the
# partial-likelihood estimates for a Cox fit (which has no intercept and no
# link until posterior(fit, time) supplies one).
.bpmfit_pars <- function(object) {
  if (.is_cox(object))
    return(list(coefficients = object$cox$coefficients,
                vcov         = object$cox$vcov))
  if (.is_survreg(object)) {
    m <- .survreg_lp(object$survreg)
    return(list(coefficients = m$coefficients, vcov = m$vcov))
  }
  list(coefficients = object$posterior$coefficients,
       vcov         = object$posterior$vcov)
}

# n and event count for printing, from either response type.
.bpmfit_n <- function(object) {
  if (.is_cox(object))
    return(list(n = object$cox$n, events = object$cox$events))
  if (.is_survreg(object))
    return(list(n = object$survreg$n, events = object$survreg$events))
  if (is.null(object$model)) return(NULL)
  y <- .as_binary01(model.response(object$model))
  list(n = length(y), events = sum(y))
}

#' Print a bpmfit object
#' @param x A `bpmfit` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' print(fit)
#' @export
print.bpmfit <- function(x, ...) {
  cat("Bayesian Prediction Model (bpmfit)\n\n")
  cat("Call:\n"); print(x$call); cat("\n")
  print(x$prior)
  cat("Fit method:", x$fit_method, "\n")
  nn <- .bpmfit_n(x)
  if (!is.null(nn))
    cat(sprintf("n = %d observations, %d events (%.1f%%)\n",
                nn$n, nn$events, 100 * nn$events / nn$n))
  cat("\nCoefficients:\n")
  print(round(.bpmfit_pars(x)$coefficients, 4))
  if (.is_cox(x) || .is_survreg(x))
    cat("\nNo intercept: this is a survival fit. Use posterior(fit, time = ...)",
        "to package\nit at a prediction horizon.\n")
  if (.is_cox(x) && is.null(x$cox$X))
    cat("No individual-level data stored; horizons available: time =",
        paste(format(vapply(x$cox$horizons, `[[`, numeric(1), "time")),
              collapse = ", "), "\n")
  invisible(x)
}

#' Summarise a bpmfit object
#'
#' Returns a coefficient table analogous to `summary.glm`.
#'
#' @param object A `bpmfit` object.
#' @param ... Ignored.
#' @return An object of class `"summary.bpmfit"`, printed via `print.summary.bpmfit`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' summary(fit)
#' @export
summary.bpmfit <- function(object, ...) {
  par  <- .bpmfit_pars(object)
  beta <- par$coefficients
  se   <- sqrt(diag(par$vcov))
  zval <- beta / se
  pval <- 2 * pnorm(-abs(zval))

  coef_table <- cbind(
    Estimate     = beta,
    `Std. Error` = se,
    `z value`    = zval,
    `Pr(>|z|)`   = pval
  )

  nn <- .bpmfit_n(object)

  structure(
    list(
      call         = object$call,
      prior        = object$prior,
      fit_method   = object$fit_method,
      n            = if (!is.null(nn)) nn$n      else NA_integer_,
      n_events     = if (!is.null(nn)) nn$events else NA_integer_,
      coefficients = coef_table
    ),
    class = "summary.bpmfit"
  )
}

#' @export
print.summary.bpmfit <- function(x, ...) {
  cat("Call:\n"); print(x$call); cat("\n")
  print(x$prior)
  cat("Fit method:", x$fit_method, "\n")
  if (!is.na(x$n))
    cat(sprintf("n = %d observations, %d events\n\n", x$n, x$n_events))
  cat("Coefficients:\n")
  printCoefmat(x$coefficients, digits = 4, signif.stars = TRUE,
               P.values = TRUE, has.Pvalue = TRUE)
  invisible(x)
}

#' Extract coefficients from a bpmfit object
#'
#' For a Cox fit these are the partial-likelihood coefficients, with no
#' intercept; use `coef(posterior(object, time))` for the packaged vector.
#'
#' @param object A `bpmfit` object.
#' @param ... Ignored.
#' @return A named numeric vector of coefficients.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' coef(fit)
#' @export
coef.bpmfit <- function(object, ...) .bpmfit_pars(object)$coefficients

#' Extract the posterior covariance matrix from a bpmfit object
#'
#' For a Cox fit this is the partial-likelihood covariance; use
#' `vcov(posterior(object, time))` for the packaged matrix, which additionally
#' carries the baseline-hazard row and column.
#'
#' @param object A `bpmfit` object.
#' @param ... Ignored.
#' @return The covariance matrix of the coefficients.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpmfit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' vcov(fit)
#' @export
vcov.bpmfit <- function(object, ...) .bpmfit_pars(object)$vcov
