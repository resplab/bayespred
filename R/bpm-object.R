#' Construct a bpm object from published estimates
#'
#' Builds a deployable `bpm` object directly from a coefficient vector and
#' covariance matrix, without access to the development data. This is the entry
#' point for working with a model someone else fitted and reported: given
#' \eqn{\hat\beta} and \eqn{\hat\Sigma} from a publication, the resulting object
#' can be used with [predict.bpm()] and [bpm_check()] exactly as if it had come
#' from [bpm_posterior()].
#'
#' `formula` is needed only to build the design matrix at prediction time. If it
#' is omitted the object still carries everything [bpm_check()] requires, but
#' [predict.bpm()] will not work.
#'
#' @param coefficients Named numeric vector of coefficients. Names must match
#'   the column names the design matrix will produce, including
#'   `"(Intercept)"` where applicable. They can be in any order.
#' @param vcov Covariance matrix of `coefficients`: square, symmetric, positive
#'   semi-definite, with dimension matching `length(coefficients)`. If it has
#'   dimnames they must agree with `names(coefficients)`.
#' @param formula One-sided or two-sided model formula, used to derive `terms`.
#'   Optional; see Details.
#' @param family `binomial()` with a logit, cloglog or probit link; or `NULL` for
#'   coefficients without an absolute risk.
#' @param contrasts Optional named list of contrasts, as stored on a fitted
#'   model. Needed only if `formula` contains factors.
#' @param xlevels Optional named list of factor levels, as stored on a fitted
#'   model. Needed only if `formula` contains factors.
#' @param tol Numeric tolerance for the symmetry and eigenvalue checks.
#'
#' @return A `bpm` object with the same structure as that returned by
#'   [bpm_posterior()].
#'
#' @seealso [bpm_posterior()], [predict.bpm()], [bpm_check()]
#'
#' @examples
#' # A published two-predictor model, reported as coefficients and covariance
#' b <- c("(Intercept)" = -1.2, x1 = 0.8, x2 = -0.5)
#' V <- diag(c(0.010, 0.004, 0.006))
#' dimnames(V) <- list(names(b), names(b))
#'
#' m <- bpm(b, V, formula = ~ x1 + x2)
#' m
#'
#' predict(m, data.frame(x1 = 0.5, x2 = -1))
#'
#' @export
bpm <- function(coefficients, vcov,
                formula   = NULL,
                family    = binomial(link = "logit"),
                contrasts = NULL,
                xlevels   = NULL,
                tol       = 1e-8) {

  if (!is.numeric(coefficients) || is.null(names(coefficients)))
    stop("`coefficients` must be a named numeric vector.", call. = FALSE)
  if (anyNA(coefficients))
    stop("`coefficients` must not contain NA.", call. = FALSE)

  nm <- names(coefficients)
  p  <- length(coefficients)

  if (anyDuplicated(nm))
    stop("`coefficients` has duplicated names.", call. = FALSE)

  vcov <- as.matrix(vcov)
  if (!is.numeric(vcov) || nrow(vcov) != p || ncol(vcov) != p)
    stop("`vcov` must be a square numeric matrix of dimension ",
         p, " x ", p, ".", call. = FALSE)
  if (anyNA(vcov))
    stop("`vcov` must not contain NA.", call. = FALSE)
  if (max(abs(vcov - t(vcov))) > tol)
    stop("`vcov` must be symmetric.", call. = FALSE)

  ev <- eigen(vcov, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -tol * max(1, max(abs(ev))))
    stop("`vcov` must be positive semi-definite (smallest eigenvalue ",
         format(min(ev), digits = 3), ").", call. = FALSE)

  if (!is.null(dimnames(vcov))) {
    for (d in dimnames(vcov)) {
      if (!is.null(d) && !identical(d, nm))
        stop("Dimnames of `vcov` do not match `names(coefficients)`.",
             call. = FALSE)
    }
  }
  dimnames(vcov) <- list(nm, nm)

  if (!is.null(family) &&
      (!identical(family$family, "binomial") ||
       !family$link %in% c("logit", "cloglog", "probit")))
    stop("Supported families are binomial with a logit, cloglog or probit ",
         "link -- cloglog for proportional-hazards models packaged at a ",
         "horizon, probit for lognormal AFT -- or NULL for a ",
         "coefficients-only object.", call. = FALSE)

  terms_obj <- NULL
  if (!is.null(formula)) {
    if (!inherits(formula, "formula"))
      stop("`formula` must be a formula.", call. = FALSE)
    terms_obj <- .strip_env(terms(formula))
  }

  # family = NULL means no link, hence no absolute risk: a coefficients-only
  # object, the same thing bpm_posterior() returns for a Cox fit with no horizon.
  structure(
    list(
      coefficients = coefficients,
      vcov         = vcov,
      family       = .clean_family(family),
      terms        = terms_obj,
      contrasts    = contrasts,
      xlevels      = xlevels,
      scale        = if (is.null(family)) "coefficients" else "risk"
    ),
    class = if (is.null(family)) c("bpm_lp", "bpm") else "bpm"
  )
}
