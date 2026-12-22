#' Flat (improper) prior
#'
#' Equivalent to unpenalised maximum likelihood (for example `glm()` for
#' logistic regression, or `survival::coxph()` for a Cox model).
#'
#' @return A prior specification object of class `c("prior_flat", "bpm_prior")`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = flat())
#' coef(fit)
#' @export
flat <- function() {
  structure(list(type = "flat"), class = c("prior_flat", "bpm_prior"))
}

#' Jeffreys prior
#'
#' Fitted via `brglm2::brglm_fit` with `type = "AS_mean"`, which implements the
#' mean bias-reducing adjusted scores (Firth 1993; Kosmidis & Firth 2021).
#' This is equivalent to a Jeffreys prior on the coefficients.
#'
#' @return A prior specification object of class `c("prior_jeffreys", "bpm_prior")`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = jeffreys())
#' coef(fit)
#' @export
jeffreys <- function() {
  structure(list(type = "jeffreys"), class = c("prior_jeffreys", "bpm_prior"))
}

#' log-F(m, m) prior
#'
#' Places an independent log-F(m, m) prior on each slope coefficient via data
#' augmentation (Greenland 2001; Hanley & Shapiro 2022). The intercept is left
#' unpenalised. Larger `m` implies stronger shrinkage toward zero.
#'
#' Approximate 95% prior intervals for the odds ratio:
#' * `m = 1`: (1/648, 648)
#' * `m = 2`: (1/39, 39)
#' * `m = 5`: (1/7.1, 7.1)
#'
#' @param m Positive numeric scalar. Pseudo-observation weight per slope.
#'   Default `2`.
#' @return A prior specification object of class `c("prior_logf", "bpm_prior")`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' coef(fit)
#' @export
log_f <- function(m = 2) {
  if (!is.numeric(m) || length(m) != 1L || m <= 0)
    stop("`m` must be a single positive number.")
  structure(list(type = "logf", m = m), class = c("prior_logf", "bpm_prior"))
}

#' Bayesian Ridge prior
#'
#' Estimates a global ridge (L2) penalty on all slope coefficients via REML,
#' using `mgcv::gam` with `paraPen`. Predictors are standardised internally;
#' coefficients are returned on the original (unstandardised) scale.
#'
#' Named `bayes_ridge()` rather than `ridge()`, which **survival** also exports.
#'
#' @return A prior specification object of class `c("prior_ridge", "bpm_prior")`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = bayes_ridge())
#' coef(fit)
#' # The same prior given as a string
#' coef(bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "bayes_ridge"))
#' @export
bayes_ridge <- function() {
  structure(list(type = "ridge"), class = c("prior_ridge", "bpm_prior"))
}

#' Deprecated: use [bayes_ridge()]
#'
#' `bridge()` was the name of the Bayesian Ridge prior in bayespred 0.1.0. It
#' is kept for backward compatibility and will be removed in a future release.
#'
#' @return The same prior specification as [bayes_ridge()].
#' @keywords internal
#' @examples
#' # Deprecated: use bayes_ridge() instead
#' identical(suppressWarnings(bridge()), bayes_ridge())
#' @export
bridge <- function() {
  .Deprecated("bayes_ridge", package = "bayespred")
  bayes_ridge()
}

#' Multivariate normal prior
#'
#' A full-covariance Gaussian prior on all coefficients, intercept included:
#' \eqn{\beta \sim N(\mu, \Sigma)}. Intended for evidence carried over from
#' elsewhere -- typically the posterior predictive distribution for a new
#' population, issued by a coordinating hub -- so that a site fits its own data
#' once, with that evidence as its prior. The fit is the posterior mode with a
#' Laplace covariance, by penalised IRLS (no sampling), and [bpm_likelihood()]
#' returns the data's contribution with the prior removed.
#'
#' Coefficients are matched to the design-matrix columns by name, so `mean`
#' must be named as `coef()` names the fitted model's coefficients
#' (`"(Intercept)"`, factor dummies such as `"grpB"`, and so on). Any order is
#' accepted; a missing or an extra name is an error.
#'
#' @param mean Named numeric vector of prior means; or a `bpm` object, whose
#'   `coefficients` and `vcov` are then used as `mean` and `cov`.
#' @param cov Prior covariance matrix: symmetric, positive definite, and
#'   ordered as `mean`. Row and column names, if present, must equal
#'   `names(mean)`. Omit when `mean` is a `bpm` object.
#' @return A prior specification object of class
#'   `c("prior_mvnormal", "bpm_prior")`.
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.5 * d$x))
#' pr  <- mvnormal(c("(Intercept)" = -1, x = 0.4),
#'                 matrix(c(0.25, 0, 0, 0.04), 2))
#' fit <- bpm_fit(y ~ x, data = d, family = "binomial", prior = pr)
#' bpm_likelihood(fit)   # the data's contribution, prior removed
#' @export
mvnormal <- function(mean, cov = NULL) {
  if (inherits(mean, "bpm")) {
    if (!is.null(cov))
      stop("Give either a bpm object or `mean` and `cov`, not both.",
           call. = FALSE)
    cov  <- mean$vcov
    mean <- mean$coefficients
  }
  nm <- names(mean)
  if (!is.numeric(mean) || is.null(nm) || anyNA(nm) || any(nm == "") ||
      anyDuplicated(nm))
    stop("`mean` must be a numeric vector with unique names matching the ",
         "model's coefficients.", call. = FALSE)
  if (any(!is.finite(mean)))
    stop("`mean` must be finite.", call. = FALSE)
  p <- length(mean)
  if (is.null(cov) || !is.numeric(cov) || !is.matrix(cov) ||
      !identical(dim(cov), c(p, p)))
    stop("`cov` must be a ", p, " x ", p, " numeric matrix.", call. = FALSE)
  if ((!is.null(rownames(cov)) && !identical(rownames(cov), nm)) ||
      (!is.null(colnames(cov)) && !identical(colnames(cov), nm)))
    stop("Row and column names of `cov` must equal `names(mean)`, in the ",
         "same order.", call. = FALSE)
  if (any(!is.finite(cov)) ||
      max(abs(cov - t(cov))) > 1e-8 * max(1, max(abs(cov))))
    stop("`cov` must be finite and symmetric.", call. = FALSE)
  cov <- (cov + t(cov)) / 2
  dimnames(cov) <- list(nm, nm)
  R <- tryCatch(chol(cov), error = function(e) NULL)
  if (is.null(R))
    stop("`cov` must be positive definite.", call. = FALSE)
  prec <- chol2inv(R)
  prec <- (prec + t(prec)) / 2
  dimnames(prec) <- list(nm, nm)
  structure(list(type = "mvnormal", mean = mean, cov = cov, precision = prec),
            class = c("prior_mvnormal", "bpm_prior"))
}

#' Coerce a prior specification
#'
#' Allows `prior` to be given as a bare string, so that
#' `bpm_fit(..., family = "binomial", prior = "jeffreys")` is equivalent to
#' `bpm_fit(..., family = "binomial", prior = jeffreys())`. Strings always use the constructor's
#' default arguments; pass the constructor itself to set them, e.g.
#' `log_f(m = 5)`.
#'
#' @param prior A `bpm_prior` object, or a single string naming one of
#'   `"flat"`, `"jeffreys"`, `"log_f"` (or `"logf"`), or `"bayes_ridge"` (or `"ridge"`).
#' @return A `bpm_prior` object.
#' @keywords internal
#' @noRd
.as_prior <- function(prior) {
  if (inherits(prior, "bpm_prior")) return(prior)

  if (is.character(prior) && length(prior) == 1L) {
    ctor <- switch(prior,
      flat     = flat,
      jeffreys = jeffreys,
      log_f    = log_f,
      logf     = log_f,
      bayes_ridge = bayes_ridge,
      ridge    = bayes_ridge,
      NULL
    )
    if (!is.null(ctor)) return(ctor())
    if (prior %in% c("mvnormal", "mvn"))
      stop("The multivariate normal prior needs its mean and covariance: ",
           "use mvnormal(mean, cov).", call. = FALSE)
    stop("Unknown prior \"", prior, "\". Choose one of ",
         "\"flat\", \"jeffreys\", \"log_f\", \"bayes_ridge\".", call. = FALSE)
  }

  masked <- .masked_priors()
  stop("`prior` must be created by flat(), jeffreys(), log_f(), bayes_ridge(), or ",
       "mvnormal(), or be one of the strings \"flat\", \"jeffreys\", ",
       "\"log_f\", \"bayes_ridge\".",
       if (length(masked)) paste0(
         "\nNote: ", paste0(names(masked), "() is currently masked by ", masked,
                            collapse = "; "),
         ". Use bayespred::", names(masked)[1L], "() instead."),
       call. = FALSE)
}

# Prior constructors that a user's call would find somewhere other than here.
.masked_priors <- function() {
  nms <- c("flat", "jeffreys", "log_f", "bayes_ridge", "mvnormal")
  ours <- asNamespace("bayespred")
  out <- vapply(nms, function(n) {
    f <- get0(n, envir = globalenv(), mode = "function")
    if (is.null(f) || identical(f, ours[[n]])) NA_character_
    else Find(function(s) exists(n, where = s, mode = "function", inherits = FALSE),
              search())
  }, character(1))
  out[!is.na(out)]
}

#' @export
print.bpm_prior <- function(x, ...) {
  msg <- switch(x$type,
    flat     = "flat (unpenalised glm)",
    jeffreys = "Jeffreys (brglm2, AS_mean)",
    logf     = sprintf("log-F(m = %g)", x$m),
    ridge    = "Bayesian Ridge (mgcv REML)",
    mvnormal = sprintf("multivariate normal (%d coefficients)",
                       length(x$mean)),
    paste("unknown:", x$type)
  )
  cat("Prior:", msg, "\n")
  invisible(x)
}
