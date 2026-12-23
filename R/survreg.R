# Parametric survival support, via survival::survreg().
#
# survreg fits a location-scale AFT model on the log-time scale,
#   log T = mu + gamma'x + sigma W,
# so with F the CDF of W the risk at horizon t is
#   pi(t | x) = F( (log t - mu - gamma'x) / sigma ),
# which is LINEAR in x under the link F^-1. The packaged model is therefore
#   beta_+(t) = ( (log t - mu)/sigma,  -gamma/sigma )
# with the link supplied by .survreg_link().
#
# Unlike the Cox case no special covariance theory is needed: survreg returns
# the joint covariance of (mu, gamma, log sigma), and the delta method with the
# Jacobian below gives the packaged covariance directly.

# Jacobian of ( a0, a ) with respect to ( mu, gamma, log sigma ).
#   a0  = (log t - mu) / sigma   da0/dmu     = -1/sigma,  da0/dlog sigma = -a0
#   a_j = -gamma_j / sigma       da_j/dgamma = -1/sigma,  da_j/dlog sigma = -a_j
# For dist = "exponential" sigma is fixed at 1 and there is no log-sigma
# column, so the Jacobian collapses to -I and the covariance passes through.
.survreg_jacobian <- function(a0, a, sigma, p, ncol_V) {
  J <- matrix(0, p, ncol_V)
  J[1L, 1L] <- -1 / sigma
  if (p > 1L) for (j in 2:p) J[j, j] <- -1 / sigma
  if (ncol_V == p + 1L) {
    J[1L, p + 1L] <- -a0
    if (p > 1L) J[2:p, p + 1L] <- -a
  }
  J
}

.survreg_pars <- function(sr, time) {
  th <- sr$coefficients
  p  <- length(th)
  s  <- sr$scale
  V  <- sr$vcov
  if (is.null(V)) V <- stats::vcov(sr)

  a0 <- unname((log(time) - th[[1L]]) / s)
  a  <- if (p > 1L) -th[-1L] / s else numeric(0)

  J   <- .survreg_jacobian(a0, a, s, p, ncol(V))
  Sig <- J %*% V %*% t(J)

  nm <- c("(Intercept)", names(th)[-1L])
  b  <- c(a0, a); names(b) <- nm
  dimnames(Sig) <- list(nm, nm)
  list(coefficients = b, vcov = Sig)
}

# Package a survreg fit as a bpm at horizon time.
.survreg_augment <- function(sr, time) {
  if (!is.numeric(time) || length(time) != 1L || !is.finite(time) || time <= 0)
    stop("`time` must be a single positive number.", call. = FALSE)
  pp <- .survreg_pars(sr$fit, time)
  structure(
    list(
      coefficients = pp$coefficients,
      vcov         = pp$vcov,
      family       = .clean_family(.survreg_link(sr$dist)),
      terms        = sr$pred_terms,
      contrasts    = sr$contrasts,
      xlevels      = sr$xlevels,
      time         = time,
      dist         = sr$dist
    ),
    class = "bpm"
  )
}

# Horizon-free variant: the slope block -gamma/sigma does not involve time, so
# it and its covariance are the same at every horizon.
.survreg_lp <- function(sr) {
  pp <- .survreg_pars(sr$fit, 1)      # time enters only the intercept
  keep <- setdiff(seq_along(pp$coefficients), 1L)
  if (!length(keep))
    stop("The model has no covariates, so there is no linear predictor.",
         call. = FALSE)
  structure(
    list(
      coefficients = pp$coefficients[keep],
      vcov         = pp$vcov[keep, keep, drop = FALSE],
      family       = NULL,
      terms        = sr$pred_terms,   # see .cox_lp(): columns selected by name
      contrasts    = sr$contrasts,
      xlevels      = sr$xlevels,
      scale        = "coefficients",
      dist         = sr$dist
    ),
    class = c("bpm_lp", "bpm")
  )
}

.bpm_fit_survreg <- function(formula, data, prior, model, cl, dist, ...) {
  if (!inherits(prior, "prior_flat"))
    stop("Parametric survival models currently support only `prior = \"flat\"`; ",
         "the log-F and Jeffreys priors are logistic-specific and ridge has ",
         "no survreg backend yet.", call. = FALSE)

  fit <- survival::survreg(formula, data = data, dist = dist,
                           model = TRUE, y = TRUE, x = TRUE, ...)

  sy <- fit$y
  if (!identical(attr(sy, "type"), "right"))
    stop("Only right-censored survival data are supported (Surv type \"",
         attr(sy, "type"), "\" was supplied).", call. = FALSE)

  labs <- attr(delete.response(fit$terms), "term.labels")
  if (!length(labs))
    stop("The model has no covariates.", call. = FALSE)

  # Packaging at any horizon needs only (theta, scale, vcov), so nothing
  # individual-level is kept -- in particular not the survreg object, which
  # holds x, y and the model frame.
  structure(
    list(
      posterior = NULL,
      survreg = list(
        fit        = list(coefficients = coef(fit), scale = fit$scale,
                          vcov = stats::vcov(fit)),
        dist       = dist,
        pred_terms = .strip_env(delete.response(fit$terms)),   # keeps predvars
        contrasts  = fit$contrasts,
        xlevels    = fit$xlevels,
        n          = nrow(sy),
        events     = sum(sy[, "status"])
      ),
      prior      = prior,
      formula    = .strip_env(formula),
      call       = cl,
      model      = if (isTRUE(model)) fit$model else NULL,
      fit_method = paste0("survreg_", dist)
    ),
    class = "bpm_fit"
  )
}

.is_survreg <- function(object) !is.null(object$survreg)
