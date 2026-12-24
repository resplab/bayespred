#' Prior for the coefficients
#'
#' Names the prior for a [bpm_fit()], with its settings.
#'
#' | `type` | Settings | Prior |
#' |:--|:--|:--|
#' | `"ridge"` | | normal around zero, with a strength learned from the data |
#' | `"log_f"` | `m` | log-F(m, m) on each slope |
#' | `"jeffreys"` | | Jeffreys prior (Firth's correction) |
#' | `"flat"` | | none: maximum likelihood |
#' | `"mvnormal"` | `mean`, `cov` | multivariate normal on all coefficients |
#'
#' [bpm_fit()] also takes the prior as a string: the name alone, as in
#' `prior = "ridge"`, or with settings that are plain numbers, as in
#' `prior = "log_f(5)"` or `"log_f(m = 5)"`. `"log_f"` alone means `m = 2`.
#'
#' @section Ridge:
#' A single ridge (L2) penalty on all slopes, estimated by REML with `mgcv::gam()`.
#' Predictors are standardised internally, and coefficients are returned on their
#' original scale.
#'
#' @section log-F:
#' An independent log-F(m, m) prior on each slope by data augmentation (Greenland
#' 2001; Hanley and Shapiro 2022). The intercept is not penalised. A larger `m`
#' shrinks more. The approximate 95% prior interval for an odds ratio is 1/648 to
#' 648 for `m = 1`, 1/39 to 39 for `m = 2`, and 1/7.1 to 7.1 for `m = 5`.
#'
#' @section Jeffreys:
#' Fitted with `brglm2::brglm_fit()` and `type = "AS_mean"`, the mean bias-reducing
#' adjusted scores (Firth 1993; Kosmidis and Firth 2021).
#' The estimates stay finite when a category has only events, or none.
#'
#' @section Multivariate normal:
#' \eqn{\beta \sim N(\mu, \Sigma)} on all coefficients, intercept included. Intended
#' for evidence carried over from elsewhere, typically the posterior predictive
#' distribution for a new population issued by a coordinating hub, so that a site
#' fits its own data once with that evidence as its prior. The fit is the posterior
#' mode with a Laplace covariance, by penalised IRLS. [bpm_likelihood()] returns the
#' contribution of the data, with the prior removed.
#'
#' `mean` is a named numeric vector. Its names must be those that `coef()` gives the
#' fitted model (`"(Intercept)"`, factor dummies such as `"grpB"`, and so on), in any
#' order; a missing or an extra name is an error. `cov` is its covariance matrix:
#' symmetric, positive definite and in the order of `mean`. Row and column names, if
#' present, must equal `names(mean)`. Instead of both, `mean` can be a `bpm` object.
#'
#' @param type Name of the prior, from the table.
#' @param ... Settings of that prior, from the table.
#' @return An object of class `"bpm_prior"`.
#' @seealso [bpm_fit()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.5 * d$x))
#' coef(bpm_fit(y ~ x, data = d, family = "binomial", prior = bpm_prior("log_f", m = 5)))
#' coef(bpm_fit(y ~ x, data = d, family = "binomial", prior = "log_f(5)"))   # the same
#' coef(bpm_fit(y ~ x, data = d, family = "binomial", prior = "ridge"))
#'
#' pr  <- bpm_prior("mvnormal", mean = c("(Intercept)" = -1, x = 0.4),
#'                  cov = matrix(c(0.25, 0, 0, 0.04), 2))
#' fit <- bpm_fit(y ~ x, data = d, family = "binomial", prior = pr)
#' bpm_likelihood(fit)   # the data's contribution, prior removed
#' @export
bpm_prior <- function(type, ...) {
  if (missing(type) || !is.character(type) || length(type) != 1L || is.na(type))
    stop("Name the prior, e.g. bpm_prior(\"ridge\"). ", .prior_choices(), call. = FALSE)
  if (grepl("(", type, fixed = TRUE)) {            # "log_f(2)"
    if (...length())
      stop("Give the settings either in the string or as arguments, not both.",
           call. = FALSE)
    p <- .parse_prior(type)
    return(.make_prior(p$type, p$settings))
  }
  .make_prior(trimws(type), list(...))
}

.make_prior <- function(type, settings) {
  make <- .PRIORS[[type]]
  if (is.null(make))
    stop("Unknown prior \"", type, "\". ", .prior_choices(), call. = FALSE)
  takes <- names(formals(make))
  given <- names(settings)
  bad   <- setdiff(given[nzchar(given)], takes)
  if (length(bad) || length(settings) > length(takes))
    stop("The \"", type, "\" prior takes ", if (length(takes))
      paste0("only ", paste0("`", takes, "`", collapse = " and ")) else "no settings",
      ".", call. = FALSE)
  do.call(make, settings)
}

# Read a prior written as a call, such as "log_f(m = 2)". It is parsed but never
# evaluated, so only a known name and plain numbers get through.
.parse_prior <- function(s) {
  e <- tryCatch(str2lang(s), error = function(err) NULL)
  if (!is.call(e) || !is.name(e[[1L]]) || !as.character(e[[1L]]) %in% names(.PRIORS))
    stop("Unknown prior \"", s, "\". ", .prior_choices(), call. = FALSE)
  type <- as.character(e[[1L]])
  number <- function(i) {
    a <- e[[i]]
    sign <- if (is.call(a) && length(a) == 2L) as.character(a[[1L]]) else ""
    if (sign %in% c("-", "+")) a <- a[[2L]]
    if (!is.numeric(a)) stop("not a number")
    if (sign == "-") -a else a
  }
  settings <- tryCatch(lapply(seq_along(e)[-1L], number), error = function(err)
    stop("In \"", s, "\", settings must be plain numbers. For anything else use ",
         "bpm_prior(\"", type, "\", ...).", call. = FALSE))
  names(settings) <- names(e)[-1L]
  list(type = type, settings = settings)
}

.prior_flat <- function()
  structure(list(type = "flat"), class = c("prior_flat", "bpm_prior"))

.prior_jeffreys <- function()
  structure(list(type = "jeffreys"), class = c("prior_jeffreys", "bpm_prior"))

.prior_log_f <- function(m = 2) {
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m <= 0)
    stop("`m` must be a single positive number.", call. = FALSE)
  structure(list(type = "log_f", m = m), class = c("prior_logf", "bpm_prior"))
}

.prior_ridge <- function()
  structure(list(type = "ridge"), class = c("prior_ridge", "bpm_prior"))

.prior_mvnormal <- function(mean, cov = NULL) {
  if (missing(mean))
    stop("The multivariate normal prior needs its mean and covariance: ",
         "bpm_prior(\"mvnormal\", mean = , cov = ).", call. = FALSE)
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
      max(abs(cov - t(cov))) > 1e-8 * max(abs(cov)))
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

.PRIORS <- list(ridge = .prior_ridge, log_f = .prior_log_f, jeffreys = .prior_jeffreys,
                flat = .prior_flat, mvnormal = .prior_mvnormal)

.prior_choices <- function()
  paste0("Choose from ", paste0("\"", names(.PRIORS), "\"", collapse = ", "), ".")

# A prior given as a string, as in prior = "ridge" or "log_f(2)".
.as_prior <- function(prior) {
  if (inherits(prior, "bpm_prior")) return(prior)
  if (is.character(prior) && length(prior) == 1L) return(bpm_prior(prior))
  stop("`prior` must be made with bpm_prior(), or be the name of a prior. ",
       .prior_choices(), call. = FALSE)
}

#' @export
print.bpm_prior <- function(x, ...) {
  msg <- switch(x$type,
    flat     = "flat (unpenalised)",
    jeffreys = "Jeffreys (brglm2, AS_mean)",
    log_f    = sprintf("log-F(m = %g)", x$m),
    ridge    = "Bayesian Ridge (mgcv REML)",
    mvnormal = sprintf("multivariate normal (%d coefficients)",
                       length(x$mean)),
    paste("unknown:", x$type)
  )
  cat("Prior:", msg, "\n")
  invisible(x)
}
