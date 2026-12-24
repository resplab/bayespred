# `approx` asks for a closed formula for the posterior mean. For the logit there is one,
# MacKay's; method = "pm_mackay" is the older way to ask for it.
.use_approx <- function(method, approx, link) {
  if (is.null(approx) || identical(approx, FALSE)) return(method)
  if (!isTRUE(approx) && !identical(approx, "mackay"))
    stop("`approx` must be TRUE, FALSE or \"mackay\".", call. = FALSE)
  if (method == "pe")
    stop("`approx` is for the posterior mean (method = \"pm\").", call. = FALSE)
  if (!identical(link, "logit"))
    stop("There is no closed formula for this model.", call. = FALSE)
  "pm_mackay"
}

# The columns in the order of the coefficients, which published ones may have changed.
.match_columns <- function(X, nm) {
  has <- colnames(X)
  if (is.null(nm) || is.null(has) || identical(nm, has)) return(X)
  extra <- setdiff(nm, has)
  gone  <- setdiff(has, nm)
  if (length(extra) || length(gone))
    stop("The coefficients do not match the predictors.",
         if (length(extra)) paste0(" No predictor for: ", paste(extra, collapse = ", "), "."),
         if (length(gone)) paste0(" No coefficient for: ", paste(gone, collapse = ", "), "."),
         " For a factor, `xlevels` in bpm() sets the order of its categories.", call. = FALSE)
  X[, nm, drop = FALSE]
}

# Internal: shared prediction core.
# `posterior` is a bpm object; `X_new` is the already-built design matrix.
.predict_bpm_core <- function(posterior, X_new, type, method, se.fit, interval,
                              approx = FALSE) {
  if (type == "response") method <- .use_approx(method, approx, posterior$family$link)
  beta    <- posterior$coefficients
  X_new   <- .match_columns(X_new, names(beta))
  V       <- posterior$vcov
  fam     <- posterior$family
  linkinv <- fam$linkinv
  eta     <- as.numeric(X_new %*% beta)
  var_eta <- as.numeric(rowSums((X_new %*% V) * X_new))
  sigma   <- sqrt(pmax(var_eta, 0))

  # SE on the same scale as `type`, matching predict.glm() convention.
  # link:     SE of the linear predictor = sigma = sqrt(x'Vx)
  # response: delta-method SE = |dmu/deta| * sigma, i.e. family$mu.eta()
  se_fit <- if (type == "link") sigma else fam$mu.eta(eta) * sigma

  # ---- type = "link" ----------------------------------------------------------
  if (type == "link") {
    if (!is.null(interval)) {
      if (!is.numeric(interval) || length(interval) != 1L ||
          interval < 0 || interval >= 1)
        stop("`interval` must be 0 (SE only) or a single number in (0, 1).",
             call. = FALSE)
      if (interval == 0)
        return(data.frame(fit = eta, se.fit = se_fit,
                          row.names = rownames(X_new)))
      z <- qnorm(1 - (1 - interval) / 2)
      return(data.frame(fit    = eta,
                        lwr    = eta - z * sigma,
                        upr    = eta + z * sigma,
                        se.fit = se_fit,
                        row.names = rownames(X_new)))
    }
    if (isTRUE(se.fit))
      return(list(fit = eta, se.fit = se_fit, residual.scale = 1))
    return(eta)
  }

  # ---- type = "response" ------------------------------------------------------
  if (identical(method, "pm_mackay") && !identical(fam$link, "logit"))
    stop('`method = "pm_mackay"` is specific to the logit link.', call. = FALSE)

  fit <- switch(method,
    pe        = linkinv(eta),
    pm        = .pm_quadrature(eta, sigma, linkinv = linkinv),
    pm_mackay = .pm_mackay(eta, sigma)
  )

  if (!is.null(interval)) {
    if (!is.numeric(interval) || length(interval) != 1L ||
        interval < 0 || interval >= 1)
      stop("`interval` must be 0 (SE only) or a single number in (0, 1).",
           call. = FALSE)
    if (interval == 0)
      return(data.frame(fit = fit, se.fit = se_fit,
                        row.names = rownames(X_new)))
    z <- qnorm(1 - (1 - interval) / 2)
    return(data.frame(fit    = fit,
                      lwr    = linkinv(eta - z * sigma),
                      upr    = linkinv(eta + z * sigma),
                      se.fit = se_fit,
                      row.names = rownames(X_new)))
  }

  if (isTRUE(se.fit))
    return(list(fit = fit, se.fit = se_fit, residual.scale = 1))

  fit
}

# ------------------------------------------------------------------------------

#' Predict from a bpm posterior object
#'
#' Computes predictions from a `bpm` object (the deployable posterior obtained
#' via [bpm_posterior()]). Requires `newdata`; no training data is stored on a
#' `bpm` object. For in-sample predictions, call [predict.bpm_fit()] on the
#' original `bpm_fit` instead.
#'
#' The interface is intentionally compatible with [stats::predict.glm()].
#' See [predict.bpm_fit()] for full parameter documentation.
#'
#' @param object A `bpm` object (obtained via [bpm_posterior()]).
#' @param newdata A data frame of new observations. Always required.
#' @param type Character: `"response"` (default) or `"link"`.
#' @param method Character: `"pm"` (default), `"pe"`, or `"pm_mackay"`.
#'   Ignored when `type = "link"`.
#' @param approx Compute the posterior mean by a closed formula instead of quadrature?
#'   `TRUE` or `"mackay"`: that of MacKay (1992), for a logit link. The same as
#'   `method = "pm_mackay"`.
#' @param se.fit Logical (default `FALSE`). If `TRUE`, return a list with
#'   `fit`, `se.fit`, and `residual.scale`, matching [stats::predict.glm()].
#' @param interval `NULL` (default), `0` (SE only, no bounds), or a coverage
#'   probability in (0, 1). Cannot be combined with `se.fit = TRUE`.
#' @param dispersion Ignored; included for [stats::predict.glm()] compatibility.
#' @param na.action Function to handle `NA`s in `newdata`. Default
#'   [stats::na.pass].
#' @param ... Currently unused.
#'
#' @return See [predict.bpm_fit()] for return-value details.
#'
#' @seealso [bpm_posterior()], [predict.bpm_fit()]
#' @examples
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
#' m <- bpm_posterior(bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = "log_f"))
#' predict(m, newdata = d[1:5, ], method = "pm")         # posterior mean
#' predict(m, newdata = d[1:5, ], approx = "mackay")     # posterior mean, MacKay
#' predict(m, newdata = d[1:5, ], method = "pe")         # plug-in
#' @export
predict.bpm <- function(object, newdata,
                        type       = c("response", "link", "terms"),
                        method     = c("pm", "pe", "pm_mackay"),
                        se.fit     = FALSE,
                        interval   = NULL,
                        approx     = FALSE,
                        dispersion = NULL,
                        na.action  = na.pass,
                        ...) {
  if (missing(newdata) || is.null(newdata))
    stop(
      "`newdata` is required for `predict.bpm()`. ",
      "To predict on the training data, call `predict()` on the `bpm_fit` ",
      "object instead.",
      call. = FALSE
    )

  # A horizon-free Cox object has no baseline hazard, hence no link and no
  # absolute risk. Its natural output is the linear predictor, so that is the
  # default -- matching survival::predict.coxph(), whose default is type = "lp".
  is_lp <- inherits(object, "bpm_lp")
  type   <- if (missing(type) && is_lp) "link" else match.arg(type)
  method <- match.arg(method)

  if (is_lp && type == "response")
    stop("This Cox object carries no baseline hazard, so absolute risk is not ",
         "defined. Use type = \"link\" for the linear predictor, or supply a ",
         "horizon: bpm_posterior(fit, time = ...).", call. = FALSE)

  if (type == "terms")
    stop("`type = 'terms'` is not implemented for bpm objects.", call. = FALSE)

  if (!is.null(interval) && isTRUE(se.fit))
    stop("`interval` and `se.fit = TRUE` cannot be used together.", call. = FALSE)

  if (is.null(object$terms))
    stop("This bpm carries no `terms`, so a design matrix cannot be built. ",
         "Rebuild it with bpm(..., formula = ).", call. = FALSE)

  tt    <- delete.response(object$terms)
  mf_nd <- .new_frame(tt, newdata, xlev = object$xlevels, na.action = na.action)
  X_new <- model.matrix(tt, mf_nd, contrasts.arg = object$contrasts)

  # A coefficients-only object drops the intercept, but its design matrix must
  # still be built from intercept-bearing terms: model.matrix() switches a
  # factor to full dummy coding when the intercept is removed, which would
  # silently produce one column too many. Select by name instead.
  if (is_lp) {
    miss <- setdiff(names(object$coefficients), colnames(X_new))
    if (length(miss))
      stop("`newdata` does not produce these model-matrix columns: ",
           paste(miss, collapse = ", "), ".", call. = FALSE)
    X_new <- X_new[, names(object$coefficients), drop = FALSE]
  }

  .predict_bpm_core(object, X_new, type, method, se.fit, interval, approx)
}

# ------------------------------------------------------------------------------

#' Predict from a bpm_fit model
#'
#' Computes predictions from a fitted `bpm_fit` object. The interface is
#' intentionally compatible with [stats::predict.glm()]: `type` controls the
#' output scale and `se.fit` requests standard errors. The additional `method`
#' argument selects the Bayesian computation used for `type = "response"`.
#'
#' When `newdata` is omitted, predictions are computed on the training data
#' using the stored model frame (requires `model = TRUE` at fit time). To
#' predict on new data from a portable, self-contained object, extract the
#' posterior with [bpm_posterior()] and call [predict.bpm()] directly.
#'
#' @param object A `bpm_fit` object.
#' @param newdata A data frame of new observations. If omitted, predictions are
#'   made on the training data (requires `model = TRUE` at fit time).
#' @param type Character string controlling the output scale (same as
#'   [stats::predict.glm()]):
#' \describe{
#'   \item{`"response"`}{(default) Predicted probability, controlled by `method`.}
#'   \item{`"link"`}{Linear predictor \eqn{\eta = x^\top\hat\beta}.
#'     `method` is ignored.}
#'   \item{`"terms"`}{Not implemented in v1.}
#' }
#' @param method Character string selecting the Bayesian computation. Only
#'   relevant when `type = "response"`:
#' \describe{
#'   \item{`"pm"`}{(default) Posterior mean via 30-point Gauss-Hermite quadrature.}
#'   \item{`"pe"`}{Plug-in estimate: `plogis(X %*% beta_hat)`. Equivalent to
#'     `predict.glm(..., type = "response")`.}
#'   \item{`"pm_mackay"`}{MacKay (1992) closed-form approximation to the PM.}
#' }
#' @param approx Compute the posterior mean by a closed formula instead of quadrature?
#'   `TRUE` or `"mackay"`: that of MacKay (1992), for a logit link. The same as
#'   `method = "pm_mackay"`.
#' @param se.fit Logical. If `TRUE`, return a list with elements `fit`,
#'   `se.fit`, and `residual.scale`, matching [stats::predict.glm()].
#'   `se.fit` is on the same scale as `type`: for `"link"` it is
#'   \eqn{\sqrt{x^\top V x}}; for `"response"` it is the delta-method
#'   approximation \eqn{\hat\mu(1-\hat\mu)\sqrt{x^\top V x}}. Default `FALSE`.
#' @param interval Either `NULL` (point predictions only, the default), `0`
#'   (return `fit` and `se.fit` without bounds), or a numeric scalar in (0, 1)
#'   giving credible interval coverage (e.g. `0.95`). Intervals are computed on
#'   the linear-predictor scale (normal approximation) and back-transformed via
#'   `plogis` for `type = "response"`. Cannot be combined with `se.fit = TRUE`.
#' @param dispersion Ignored. Included for compatibility with
#'   [stats::predict.glm()]; the binomial dispersion is always 1.
#' @param na.action Function to handle `NA`s in `newdata`. Default
#'   [stats::na.pass], matching [stats::predict.glm()].
#' @param ... Currently unused.
#'
#' @return
#' \itemize{
#'   \item If `interval = NULL` and `se.fit = FALSE`: a numeric vector.
#'   \item If `interval = 0`: a data frame with columns `fit` and `se.fit`
#'     only — no bounds. `se.fit` is on the same scale as `type`.
#'   \item If `interval` is in (0, 1): a data frame with columns `fit`,
#'     `lwr`, `upr`, and `se.fit` (on the same scale as `type`).
#'   \item If `se.fit = TRUE`: a list with elements `fit`, `se.fit`, and
#'     `residual.scale` (1 for binomial).
#' }
#'
#' @details
#' The marginal posterior of the linear predictor is approximated as
#' \deqn{\eta_i \mid \text{data} \approx N(x_i^\top\hat\beta,\; x_i^\top V x_i).}
#' All credible intervals and standard errors are derived from this
#' approximation. For `type = "response"` the PM point estimate lies inside
#' but not at the centre of the interval (Jensen's inequality).
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(200), y = rbinom(200, 1, 0.3))
#' fit <- bpm_fit(y ~ x, data = d, family = "binomial", prior = "log_f")
#'
#' # glm-style
#' predict(fit, data.frame(x = 0.5), type = "response")
#' predict(fit, data.frame(x = 0.5), type = "link")
#' predict(fit, data.frame(x = 0.5), type = "link",    se.fit = TRUE)
#' predict(fit, data.frame(x = 0.5), type = "response", se.fit = TRUE)
#'
#' # Bayesian extensions
#' predict(fit, data.frame(x = 0.5), method = "pm",   interval = 0.95)
#' predict(fit, data.frame(x = 0.5), type = "link",   interval = 0.95)
#'
#' @export
predict.bpm_fit <- function(object, newdata,
                        type       = c("response", "link", "terms"),
                        method     = c("pm", "pe", "pm_mackay"),
                        se.fit     = FALSE,
                        interval   = NULL,
                        approx     = FALSE,
                        dispersion = NULL,
                        na.action  = na.pass,
                        ...) {
  if (identical(method, "pm_proj"))
    stop(
      '`method = "pm_proj"` is no longer available on bpm_fit objects. ',
      "Use `predict(bpm_project(fit), newdata)` instead.",
      call. = FALSE
    )

  if (.is_cox(object) || .is_survreg(object))
    stop("A survival fit has no predictions until a horizon is chosen. ",
         "Use predict(bpm_posterior(object, time = ...), newdata).", call. = FALSE)

  type   <- match.arg(type)
  method <- match.arg(method)

  if (type == "terms")
    stop("`type = 'terms'` is not implemented for bpm_fit objects.", call. = FALSE)

  if (!is.null(interval) && isTRUE(se.fit))
    stop("`interval` and `se.fit = TRUE` cannot be used together.", call. = FALSE)

  # ---- build prediction design matrix ----------------------------------------
  post <- object$posterior
  if (missing(newdata) || is.null(newdata)) {
    if (is.null(object$model))
      stop("No model frame stored. Refit with `model = TRUE` or supply `newdata`.",
           call. = FALSE)
    X_new <- model.matrix(post$terms, object$model,
                          contrasts.arg = post$contrasts)
  } else {
    tt    <- delete.response(post$terms)
    mf_nd <- .new_frame(tt, newdata, xlev = post$xlevels,
                         na.action = na.action)
    X_new <- model.matrix(tt, mf_nd, contrasts.arg = post$contrasts)
  }

  .predict_bpm_core(post, X_new, type, method, se.fit, interval, approx)
}
