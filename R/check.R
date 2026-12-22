# Model-data compatibility test.
#
# Compares a transferred model (the prior) against the likelihood contributed
# by a new sample, via the Mahalanobis distance between the two coefficient
# vectors in the metric of their combined covariance.  This is the multivariate
# normal-normal conflict diagnostic of Marshall & Spiegelhalter (2007), applied
# prospectively rather than cross-validatorily.

# ---- internals ---------------------------------------------------------------

# d' V^{-1} d, via Cholesky.
.quad_form <- function(d, V) {
  R <- tryCatch(chol(V), error = function(e)
    stop("Combined covariance is not positive definite; cannot compute the ",
         "test statistic.", call. = FALSE))
  sum(backsolve(R, d, transpose = TRUE)^2)
}

# Component of d' V^{-1} d lying in the column space of M.
.quad_proj <- function(d, V, M) {
  M  <- as.matrix(M)
  WM <- solve(V, M)
  A  <- crossprod(M, WM)
  b  <- crossprod(WM, d)
  as.numeric(crossprod(b, solve(A, b)))
}

# Pull (coefficients, vcov) out of the prior argument.
.check_prior <- function(x) {
  if (inherits(x, "bpm_fit")) x <- bpm_posterior(x)
  if (!is.list(x) || is.null(x$coefficients) || is.null(x$vcov))
    stop("`prior` must be a bpm object, a bpm_fit, or a list with ",
         "`coefficients` and `vcov`.", call. = FALSE)
  list(coefficients = x$coefficients, vcov = as.matrix(x$vcov))
}

# Pull (coefficients, vcov) out of the local argument.
.check_local <- function(x) {
  if (inherits(x, "bpm"))
    stop("`local` must carry the new sample's likelihood, not its posterior. ",
         "A bpm object already contains the prior's information, so comparing ",
         "it with `prior` double-counts and the test loses its validity. ",
         "Pass the bpm_fit itself, or `bpm_likelihood(fit)`.", call. = FALSE)
  if (inherits(x, "bpm_fit")) x <- bpm_likelihood(x)
  if (!is.list(x) || is.null(x$coefficients) || is.null(x$vcov))
    stop("`local` must be a bpm_fit, the result of `bpm_likelihood()`, or a list ",
         "with `coefficients` and `vcov`.", call. = FALSE)
  list(coefficients = x$coefficients, vcov = as.matrix(x$vcov))
}

# ---- main --------------------------------------------------------------------

#' Test whether a model is compatible with a new sample
#'
#' Tests the null hypothesis that a transferred model is compatible with data
#' from a new population: that the new population's coefficient vector is a
#' draw from the model's own uncertainty. The statistic is the Mahalanobis
#' distance between the model's coefficients and those estimated locally,
#' in the metric of their combined covariance:
#'
#' \deqn{T = (\tilde\beta - \hat\beta)^\top
#'           (\hat\Sigma + \Psi + \tilde\Sigma)^{-1}
#'           (\tilde\beta - \hat\beta) \sim \chi^2_p}
#'
#' Because the transferred model supplies its own covariance, the null is
#' *simple* — there are no free parameters — so the reference distribution is
#' fully specified. This is the multivariate normal-normal case of the conflict
#' diagnostic of Marshall & Spiegelhalter (2007), used prospectively: `prior`
#' must not have seen the data behind `local`, or the two are dependent and the
#' test is invalid.
#'
#' @section Metric:
#' The covariance in the metric is the **sum** of the two, not the model's
#' alone. Using \eqn{\hat\Sigma} by itself treats the local estimate as exact;
#' using \eqn{\tilde\Sigma} by itself treats the transferred model as exact.
#' Both over-reject.
#'
#' @section Decomposition:
#' The statistic is split into nested orthogonal components in the same metric,
#' summing to the total:
#' \describe{
#'   \item{Calibration-in-the-large}{1 df, the intercept direction.}
#'   \item{Calibration slope}{1 df, the direction that scales all slopes by a
#'     common factor.}
#'   \item{Shape}{\eqn{p-2} df, the remainder: coefficient conflict that no
#'     recalibration can absorb.}
#' }
#' Components are computed sequentially, so the slope component is adjusted for
#' the intercept and the shape component for both.
#'
#' @section Power:
#' When the local sample is small, \eqn{\tilde\Sigma} dominates the metric, the
#' statistic shrinks toward zero and the test cannot reject. That is correct
#' behaviour — it will not flag conflict on the basis of local noise — but it
#' means a non-significant result from a small sample is weak evidence of
#' compatibility rather than evidence of it.
#'
#' @param prior The transferred model, as a `bpm` object (see [bpm()] and
#'   [bpm_posterior()]), a `bpm_fit`, or any list carrying `coefficients` and
#'   `vcov`.
#' @param local The new sample's likelihood contribution: a `bpm_fit` (from
#'   which [bpm_likelihood()] is taken), the result of [bpm_likelihood()], or a list
#'   carrying `coefficients` and `vcov`. A `bpm` object is rejected — see
#'   Details.
#' @param Psi Between-population covariance \eqn{\Psi}. `NULL` (default) for
#'   the fixed-effect case; a scalar for a random-intercept variance
#'   \eqn{\sigma_0^2}, applied to the intercept only; or a full \eqn{p \times p}
#'   matrix.
#' @param ... Currently unused.
#'
#' @return An object of class `"bpm_check"` with elements `statistic`, `df`,
#'   `p.value`, `components` (a data frame with one row per component),
#'   `delta` (the coefficient difference), `vcov` (the combined covariance),
#'   and `call`.
#'
#' @references
#' Marshall EC, Spiegelhalter DJ (2007). Identifying outliers in Bayesian
#' hierarchical models: a simulation-based approach. *Bayesian Analysis*
#' 2(2), 409-444. \doi{10.1214/07-BA218}
#'
#' @seealso [bpm()], [bpm_posterior()], [bpm_likelihood()]
#'
#' @examples
#' set.seed(1)
#' dev <- data.frame(x1 = rnorm(500), x2 = rnorm(500))
#' dev$y <- rbinom(500, 1, plogis(-1 + 0.8 * dev$x1 - 0.5 * dev$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = dev, family = "binomial", prior = log_f(m = 2))
#'
#' # A compatible new sample
#' new <- data.frame(x1 = rnorm(400), x2 = rnorm(400))
#' new$y <- rbinom(400, 1, plogis(-1 + 0.8 * new$x1 - 0.5 * new$x2))
#' bpm_check(fit, bpm_fit(y ~ x1 + x2, data = new, family = "binomial", prior = flat()))
#'
#' # A population with a shifted intercept
#' shift <- data.frame(x1 = rnorm(400), x2 = rnorm(400))
#' shift$y <- rbinom(400, 1, plogis(0.7 + 0.8 * shift$x1 - 0.5 * shift$x2))
#' bpm_check(fit, bpm_fit(y ~ x1 + x2, data = shift, family = "binomial", prior = flat()))
#'
#' @export
bpm_check <- function(prior, local, Psi = NULL, ...) {
  cl <- match.call()

  pr <- .check_prior(prior)
  lo <- .check_local(local)

  nm <- names(pr$coefficients)
  if (is.null(nm) || is.null(names(lo$coefficients)))
    stop("Both `prior` and `local` must have named coefficients.", call. = FALSE)
  if (!setequal(nm, names(lo$coefficients)))
    stop("`prior` and `local` have different coefficient names, so the ",
         "difference is undefined.\n  only in `prior`: ",
         paste(setdiff(nm, names(lo$coefficients)), collapse = ", "),
         "\n  only in `local`: ",
         paste(setdiff(names(lo$coefficients), nm), collapse = ", "),
         call. = FALSE)

  p  <- length(nm)
  b0 <- pr$coefficients[nm]
  b1 <- lo$coefficients[nm]
  V0 <- pr$vcov[nm, nm, drop = FALSE]
  V1 <- lo$vcov[nm, nm, drop = FALSE]

  # ---- between-population covariance ----
  P <- matrix(0, p, p, dimnames = list(nm, nm))
  if (!is.null(Psi)) {
    if (is.matrix(Psi)) {
      if (nrow(Psi) != p || ncol(Psi) != p)
        stop("`Psi` must be ", p, " x ", p, ".", call. = FALSE)
      P[] <- Psi
    } else if (is.numeric(Psi) && length(Psi) == 1L) {
      if (!"(Intercept)" %in% nm)
        stop("Scalar `Psi` is interpreted as a random-intercept variance, ",
             "but there is no intercept. Supply a full matrix.", call. = FALSE)
      if (Psi < 0) stop("`Psi` must be non-negative.", call. = FALSE)
      P["(Intercept)", "(Intercept)"] <- Psi
    } else {
      stop("`Psi` must be NULL, a non-negative scalar, or a ", p, " x ", p,
           " matrix.", call. = FALSE)
    }
  }

  d <- as.numeric(b1 - b0)
  V <- V0 + V1 + P

  stat <- .quad_form(d, V)

  # Coefficients-only inputs (a horizon-free Cox model) test the covariate
  # effects with no baseline hazard; record it so the result says so.
  cf_scale <- inherits(prior, "bpm_lp") ||
    identical(prior$scale, "coefficients") ||
    identical(local$scale, "coefficients")

  # ---- nested decomposition ----
  has_int <- "(Intercept)" %in% nm
  dirs <- list()

  if (has_int) {
    e0 <- as.numeric(nm == "(Intercept)")
    dirs[["Calibration-in-the-large"]] <- e0
  }
  u <- as.numeric(b0)
  if (has_int) u[nm == "(Intercept)"] <- 0
  if (any(abs(u) > 0)) dirs[["Calibration slope"]] <- u

  cum <- NULL; prev_stat <- 0; prev_df <- 0L
  rows <- list()
  for (lab in names(dirs)) {
    cum <- cbind(cum, dirs[[lab]])
    this <- .quad_proj(d, V, cum)
    rows[[lab]] <- c(max(this - prev_stat, 0), ncol(cum) - prev_df)
    prev_stat <- this; prev_df <- ncol(cum)
  }
  rows[["Shape"]] <- c(max(stat - prev_stat, 0), p - prev_df)

  comp <- data.frame(
    component = names(rows),
    statistic = vapply(rows, `[`, numeric(1), 1L),
    df        = as.integer(vapply(rows, `[`, numeric(1), 2L)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  comp$p.value <- ifelse(comp$df > 0L,
                         pchisq(comp$statistic, comp$df, lower.tail = FALSE),
                         NA_real_)

  structure(
    list(
      statistic  = stat,
      df         = p,
      p.value    = pchisq(stat, p, lower.tail = FALSE),
      components = comp,
      delta      = setNames(d, nm),
      vcov       = V,
      Psi        = P,
      scale      = if (cf_scale) "coefficients" else "risk",
      call       = cl
    ),
    class = "bpm_check"
  )
}

#' Print a compatibility test
#'
#' @param x A `bpm_check` object.
#' @param digits Number of significant digits.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
#' new <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' new$y <- rbinom(300, 1, plogis(-1 + 0.8 * new$x1 - 0.5 * new$x2))
#' print(bpm_check(fit, bpm_fit(y ~ x1 + x2, data = new, family = "binomial", prior = flat())))
#' @export
print.bpm_check <- function(x, digits = 4, ...) {
  cat("Model-data compatibility test\n")
  if (identical(x$scale, "coefficients"))
    cat("Coefficients only: no baseline hazard, so calibration-in-the-large\n",
        "is not testable and absolute risk is not compared.\n", sep = "")
  cat("\n")
  cat(sprintf("Overall:  X2 = %s on %d df,  p = %s\n",
              format(x$statistic, digits = digits),
              x$df,
              format.pval(x$p.value, digits = digits, eps = 1e-16)))
  cat("\nComponents:\n")
  tab <- x$components
  out <- data.frame(
    `X2`      = format(tab$statistic, digits = digits),
    df        = tab$df,
    `p value` = ifelse(is.na(tab$p.value), "",
                       format.pval(tab$p.value, digits = digits, eps = 1e-16)),
    row.names = tab$component,
    check.names = FALSE
  )
  print(out)
  cat("\nH0: the new sample's coefficients are a draw from the model's",
      "own uncertainty.\n")
  invisible(x)
}
