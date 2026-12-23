#' Project a bpm_fit onto a simplified deployable model
#'
#' Fits an equation to the risks of a model, used as soft labels. The risks are those that
#' `type` names:
#'
#' * `"pm"` — the posterior mean of each person's risk. Plugging the predictors into the
#'   equation then gives the posterior mean, approximately, with nothing left to average.
#'   With the predictors of the model itself this is called self-projection in Sadatsafavi
#'   and Riley (2026).
#' * `"pe"` — the risk at the point estimate. Useful with fewer predictors or another
#'   `family`; otherwise the equation is that of the model.
#' * `"full"` — the whole posterior, giving a new posterior with a covariance matrix. Not yet
#'   available.
#'
#' The result for `"pm"` and `"pe"` is a self-contained equation that needs only base R for
#' predictions. It has no intervals.
#'
#' @param object A `bpm_fit` object.
#' @param type What to project: `"pm"` (default) or `"pe"`; `"full"` is reserved.
#' @param formula Formula for the projection model. `NULL` (default) uses the
#'   same formula as `object` (self-projection). A one- or two-sided formula
#'   (LHS is ignored) overrides this, e.g. `~ age + sex`.
#' @param data Data frame used to compute PM predictions and fit the projection.
#'   Can be the original development sample or a different dataset (e.g. local
#'   data from a new site). When omitted, the model frame stored on `object` is
#'   used (requires `model = TRUE` at fit time).
#' @param family Family object for the projection fit. `NULL` (default) reuses
#'   `object$posterior$family`.
#' @param compute_divergence Logical (default `TRUE`). If `TRUE`, compute the
#'   median KL divergence and median Jensen-Shannon divergence (both in bits)
#'   between the full model's PM predictions and the projected model's fitted
#'   values on the development sample. These are stored as `$kl_median` and
#'   `$js_median` on the returned object.
#' @param ... Currently unused.
#'
#' @return An object of class `"bpm_proj_pm"` with elements
#'   `coefficients`, `terms`, `contrasts`, `xlevels`, `family`, `call`,
#'   `kl_median`, and `js_median`.
#' @seealso [predict.bpm_proj_pm()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "ridge")
#' proj <- bpm_project(fit, type = "pm")
#' proj
#' predict(proj, newdata = d[1:5, ])
#' @export
bpm_project <- function(object, type = c("pm", "pe", "full"),
                       formula = NULL, data = NULL, family = NULL,
                       compute_divergence = TRUE, ...) {
  .no_dots(..., .fn = "bpm_project")
  if (inherits(type, "formula")) {        # bpm_project(fit, ~ x1)
    formula <- type
    type <- "pm"
  }
  type <- match.arg(type)
  cl <- match.call()
  if (type == "full")
    stop('type = "full" projection is not yet implemented.', call. = FALSE)
  out <- .bpm_proj_pm(object, formula = formula, data = data, family = family,
                      compute_divergence = compute_divergence, type = type)
  out$type <- type
  out$call <- cl   # show the user's bpm_project() call, not the internal helper's
  out
}

# ------------------------------------------------------------------------------
# Internal helpers

# Per-observation KL divergence D_KL(p || q) in bits.
.kl_bits <- function(p, q) {
  p * log2(p / q) + (1 - p) * log2((1 - p) / (1 - q))
}

# Per-observation Jensen-Shannon divergence in bits (symmetric, bounded [0,1]).
.js_bits <- function(p, q) {
  m <- (p + q) / 2
  0.5 * .kl_bits(p, m) + 0.5 * .kl_bits(q, m)
}

# Compute median KL and JS divergence; replace non-finite values with NA and
# warn if any are found.
.divergence_summary <- function(pm, q_fitted) {
  kl  <- .kl_bits(pm, q_fitted)
  js  <- .js_bits(pm, q_fitted)
  bad <- !is.finite(kl) | !is.finite(js)
  if (any(bad)) {
    kl[bad] <- NA_real_
    js[bad] <- NA_real_
    warning(
      sum(bad), " observation(s) produced non-finite divergence values ",
      "(projected probabilities outside (0, 1)); set to NA.",
      call. = FALSE
    )
  }
  list(kl_median = median(kl, na.rm = TRUE),
       js_median = median(js, na.rm = TRUE))
}

# ------------------------------------------------------------------------------
# Internal PM projection implementation

.bpm_proj_pm <- function(object, formula = NULL, data = NULL, family = NULL,
                         compute_divergence = TRUE, type = "pm") {
  cl <- match.call()
  label <- function(mu, sig) if (type == "pe") stats::plogis(mu) else .pm_quadrature(mu, sig)

  if (isTRUE(.is_cox(object)) || isTRUE(.is_survreg(object)))
    stop("Projection of a survival fit is not implemented.", call. = FALSE)

  post        <- object$posterior
  proj_family <- if (is.null(family)) post$family else family

  # .pm_quadrature() below takes the posterior mean of plogis(eta), so the
  # SOURCE posterior must be logit. `proj_family` is the target of the
  # projection and may be anything glm.fit() accepts -- gaussian/identity gives
  # a linear probability model, which is a supported use.
  if (!identical(post$family$link, "logit"))
    stop("Projection currently supports only a logit-linked posterior.",
         call. = FALSE)

  if (is.null(formula)) {
    # Self-projection -----------------------------------------------------------
    if (!is.null(object$model)) {
      X_dev <- model.matrix(post$terms, object$model,
                            contrasts.arg = post$contrasts)
    } else if (!is.null(data)) {
      tt    <- delete.response(post$terms)
      mf    <- .new_frame(tt, data, xlev = post$xlevels)
      X_dev <- model.matrix(tt, mf, contrasts.arg = post$contrasts)
    } else {
      stop(
        "No model frame stored on this object. ",
        "Supply `data` or refit with `model = TRUE`.",
        call. = FALSE
      )
    }
    mu  <- as.numeric(X_dev %*% post$coefficients)
    sig <- sqrt(pmax(as.numeric(rowSums((X_dev %*% post$vcov) * X_dev)), 0))
    pm  <- label(mu, sig)
    fit <- suppressWarnings(glm.fit(X_dev, pm, family = proj_family))

    div <- if (isTRUE(compute_divergence))
      .divergence_summary(pm, fit$fitted.values)
    else
      list(kl_median = NA_real_, js_median = NA_real_)

    structure(
      list(
        coefficients = fit$coefficients,
        terms        = post$terms,
        contrasts    = post$contrasts,
        xlevels      = post$xlevels,
        family       = .clean_family(proj_family),
        kl_median    = div$kl_median,
        js_median    = div$js_median,
        call         = cl
      ),
      class = "bpm_proj_pm"
    )

  } else {
    # Custom projection ---------------------------------------------------------
    if (is.null(data))
      stop("Supply `data` for custom projection.", call. = FALSE)

    tt_dev <- delete.response(post$terms)
    mf_dev <- .new_frame(tt_dev, data, xlev = post$xlevels)
    X_dev  <- model.matrix(tt_dev, mf_dev, contrasts.arg = post$contrasts)

    mu  <- as.numeric(X_dev %*% post$coefficients)
    sig <- sqrt(pmax(as.numeric(rowSums((X_dev %*% post$vcov) * X_dev)), 0))
    pm  <- label(mu, sig)

    if (length(formula) == 3L) formula <- formula[-2L]
    proj_terms     <- terms(formula, data = data)
    mf_proj        <- model.frame(proj_terms, data)
    # These terms remember spline knots and the like; without them predict() would
    # work them out again from the new data.
    proj_terms     <- attr(mf_proj, "terms")
    X_proj         <- model.matrix(proj_terms, mf_proj)
    proj_contrasts <- attr(X_proj, "contrasts")
    proj_xlevels   <- .get_xlevels(proj_terms, mf_proj)

    fit <- suppressWarnings(glm.fit(X_proj, pm, family = proj_family))

    div <- if (isTRUE(compute_divergence))
      .divergence_summary(pm, fit$fitted.values)
    else
      list(kl_median = NA_real_, js_median = NA_real_)

    structure(
      list(
        coefficients = fit$coefficients,
        terms        = .strip_env(proj_terms),
        contrasts    = proj_contrasts,
        xlevels      = proj_xlevels,
        family       = .clean_family(proj_family),
        kl_median    = div$kl_median,
        js_median    = div$js_median,
        call         = cl
      ),
      class = "bpm_proj_pm"
    )
  }
}

# ------------------------------------------------------------------------------

#' Predict from a PM-projected model
#'
#' @param object A `bpm_proj_pm` object returned by [bpm_project()].
#' @param newdata A data frame of new observations.
#' @param type `"response"` (default) for predicted probability;
#'   `"link"` for the linear predictor.
#' @param na.action Function to handle `NA`s in `newdata`. Default
#'   [stats::na.pass].
#' @param ... Currently unused.
#' @return A numeric vector.
#' @seealso [bpm_project()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "ridge")
#' predict(bpm_project(fit), newdata = d[1:5, ])
#' @export
predict.bpm_proj_pm <- function(object, newdata,
                               type      = c("response", "link"),
                               na.action = na.pass, ...) {
  type <- match.arg(type)
  tt   <- delete.response(object$terms)
  mf   <- .new_frame(tt, newdata, xlev = object$xlevels, na.action = na.action)
  X    <- model.matrix(tt, mf, contrasts.arg = object$contrasts)
  eta  <- as.numeric(X %*% object$coefficients)
  if (type == "link") return(eta)
  as.numeric(object$family$linkinv(eta))
}

#' Extract coefficients from a bpm_proj_pm object
#' @param object A `bpm_proj_pm` object.
#' @param ... Ignored.
#' @return A named numeric vector of coefficients.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "ridge")
#' coef(bpm_project(fit))
#' @export
coef.bpm_proj_pm <- function(object, ...) object$coefficients

#' Print a bpm_proj_pm object
#' @param x A `bpm_proj_pm` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' fit <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "ridge")
#' print(bpm_project(fit))
#' @export
print.bpm_proj_pm <- function(x, ...) {
  cat(if (identical(x$type, "pe")) "PE" else "PM", "-Projected Prediction Model\n\n", sep = "")
  cat("Call:\n"); print(x$call); cat("\n")
  cat("Coefficients:\n")
  print(round(x$coefficients, 4))
  if (!is.na(x$kl_median)) {
    cat("\nProjection accuracy (development sample):\n")
    cat(sprintf("  Median KL divergence: %.5f bits\n", x$kl_median))
    cat(sprintf("  Median JS divergence: %.5f bits\n", x$js_median))
  }
  invisible(x)
}
