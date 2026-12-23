# Cox proportional hazards support.
#
# A Cox model carries no intercept and no link until a prediction horizon is
# fixed. Once time is chosen it is packaged in the usual (mean, covariance, link)
# form by appending the log baseline cumulative hazard:
#
#   beta_+(time) = (log H0(time), beta),   x_tilde = (1, x),
#   g^-1(eta)   = 1 - exp(-exp(eta))                       [complementary log-log]
#
# The joint covariance of beta_hat and Breslow's H0_hat follows Tsiatis (1981)
# within the Andersen-Gill counting-process framework; see Lopuhaa & Nane (2013)
# for the asymptotic linear representation and Lin (2007) for review. With
# V = Var(beta_hat), S0(t) = sum_{j in R(t)} w_j, S1(t) = sum_{j in R(t)} w_j x_j
# and w_j = exp(beta' x_j),
#
#   H0(time)   = sum_{t_k <= time} d_k / S0(t_k)
#   sigma^2_H = sum_{t_k <= time} d_k / S0(t_k)^2
#   d_vec     = sum_{t_k <= time} d_k S1(t_k) / S0(t_k)^2      [= -dH0/dbeta]
#
# and the delta method on the log scale gives the block matrix assembled in
# .cox_augment() below.

# Risk-set sums of a Cox model at `beta`, one row for each term of the partial
# likelihood: its event time `et`, the reciprocal `a` of the risk-set total, and the
# weighted mean `xbar` of the predictors. With Efron's method the tied events of a
# time leave the risk set one share at a time.
.cox_sums <- function(X, obs_time, status, beta, ties = "breslow") {
  if (!ties %in% c("breslow", "efron"))
    stop("`ties` must be \"breslow\" or \"efron\".", call. = FALSE)
  if (!any(status == 1))
    stop("No events in the data; the baseline hazard is not identified.",
         call. = FALSE)
  w   <- as.numeric(exp(X %*% beta))
  ord <- order(obs_time)
  ts  <- obs_time[ord]; ws <- w[ord]; ev <- status[ord] == 1
  Xw  <- X[ord, , drop = FALSE] * ws
  # The risk set for time t is {j : obs_time_j >= t}; with ts ascending these are
  # the trailing entries, so reverse-cumulative sums give the totals at every row.
  back <- function(M) {
    M[] <- apply(M, 2L, function(v) rev(cumsum(rev(v))))
    M
  }
  et  <- unique(ts[ev])
  idx <- match(et, ts)                 # first row at each distinct event time
  dk  <- tabulate(match(ts[ev], et), nbins = length(et))
  S0  <- rev(cumsum(rev(ws)))[idx]
  S1  <- back(Xw)[idx, , drop = FALSE]
  k   <- rep(seq_along(et), dk)
  share <- if (ties == "efron") (sequence(dk) - 1) / dk[k] else 0
  if (any(share > 0)) {
    g   <- match(ts[ev], et)
    D0  <- as.vector(rowsum(ws[ev], g))
    D1  <- rowsum(Xw[ev, , drop = FALSE], g)
    den <- S0[k] - share * D0[k]
    num <- S1[k, , drop = FALSE] - share * D1[k, , drop = FALSE]
  } else {
    den <- S0[k]
    num <- S1[k, , drop = FALSE]
  }
  list(et = et[k], a = 1 / den, xbar = unname(num) / den, share = share)
}

# Baseline quantities at a single horizon: H0, sigma^2_H and d_vec, in the notation
# above. `obs_time` is the observed event or censoring time of each subject; `time` is
# the prediction horizon.
.breslow_parts <- function(X, obs_time, status, beta, time, ties = "breslow") {
  s    <- .cox_sums(X, obs_time, status, beta, ties)
  keep <- s$et <= time
  if (!any(keep))
    stop("No events at or before time = ", format(time),
         "; log H0(time) is not defined.", call. = FALSE)
  if (time > max(obs_time))
    warning("time = ", format(time), " exceeds the largest observed time (",
            format(max(obs_time)), "); H0 is held flat beyond the last event.",
            call. = FALSE)
  a <- s$a[keep]
  list(H0 = sum(a), s2H = sum(a^2),
       d_vec = as.numeric(colSums(s$xbar[keep, , drop = FALSE] * a)))
}

# Package a Cox fit as a bpm at horizon time.
.cox_augment <- function(cox, time) {
  time <- .check_horizons(time, single = TRUE)

  beta <- cox$coefficients
  V    <- cox$vcov
  br   <- .breslow_parts(cox$X, cox$time, cox$status, beta, time, cox$ties)

  H0 <- br$H0; d <- br$d_vec
  Vd <- as.numeric(V %*% d)

  p     <- length(beta) + 1L
  Sigma <- matrix(0, p, p)
  Sigma[1L, 1L]   <- (br$s2H + sum(d * Vd)) / H0^2
  Sigma[1L, -1L]  <- -Vd / H0
  Sigma[-1L, 1L]  <- -Vd / H0
  Sigma[-1L, -1L] <- V

  # The first element is named "(Intercept)" so that the object behaves like any
  # other bpm downstream -- model.matrix() supplies the leading 1, and the
  # calibration-in-the-large component of bpm_check() refers to it. For a Cox
  # model it is log H0(time).
  nm <- c("(Intercept)", names(beta))
  coefs <- c(log(H0), beta)
  names(coefs) <- nm
  dimnames(Sigma) <- list(nm, nm)

  structure(
    list(
      coefficients = coefs,
      vcov         = Sigma,
      family       = .clean_family(binomial(link = "cloglog")),
      terms        = cox$pred_terms,
      contrasts    = cox$contrasts,
      xlevels      = cox$xlevels,
      time          = time,
      H0           = H0
    ),
    class = "bpm"
  )
}

# The bpm at a horizon: the one stored at fit time if `time` included it,
# otherwise built from the stored data. A fit made with model = FALSE has no
# data, so only its stored horizons are available.
.cox_posterior <- function(cox, time) {
  time <- .check_horizons(time, single = TRUE)
  if (length(cox$horizons)) {
    stored <- vapply(cox$horizons, `[[`, numeric(1), "time")
    i <- which(abs(stored - time) <= sqrt(.Machine$double.eps) * max(1, time))
    if (length(i)) return(cox$horizons[[i[1L]]])
  }
  if (is.null(cox$X)) {
    stored <- vapply(cox$horizons, `[[`, numeric(1), "time")
    stop("This fit holds no individual-level data (model = FALSE), and the ",
         "baseline hazard is stored only at time = ",
         paste(format(stored), collapse = ", "), ". Refit with that horizon ",
         "in `time`, or with model = TRUE.", call. = FALSE)
  }
  .cox_augment(cox, time)
}

# Package a Cox fit with no horizon: coefficients only, no baseline hazard and
# therefore no link. Predictions are limited to the linear predictor.
.cox_lp <- function(cox) {
  structure(
    list(
      coefficients = cox$coefficients,
      vcov         = cox$vcov,
      family       = NULL,
      # Intercept-bearing terms on purpose; predict() selects the columns it
      # needs by name, so factor contrasts stay identical to the packaged form.
      terms        = cox$pred_terms,
      contrasts    = cox$contrasts,
      xlevels      = cox$xlevels,
      scale        = "coefficients"
    ),
    class = c("bpm_lp", "bpm")
  )
}

# Fit the Cox model and stash everything needed to package it at any horizon.
.bpm_fit_cox <- function(formula, data, prior, model, cl, time = NULL,
                        ties = "breslow", ...) {
  if (!inherits(prior, "prior_flat"))
    stop("Cox models currently support only `prior = \"flat\"`; the log-F and ",
         "Jeffreys priors are logistic-specific and the ridge backend has no ",
         "Cox equivalent yet.", call. = FALSE)
  if (!isTRUE(model) && is.null(time))
    stop("A Cox fit with model = FALSE needs `time`. Without the individual ",
         "event times the baseline hazard cannot be rebuilt later, so the ",
         "horizons must be fixed now.", call. = FALSE)

  fit <- survival::coxph(formula, data = data, ties = ties,
                         x = TRUE, y = TRUE, model = TRUE, ...)

  sy <- fit$y
  if (!identical(attr(sy, "type"), "right"))
    stop("Only right-censored survival data are supported (Surv type \"",
         attr(sy, "type"), "\" was supplied).", call. = FALSE)

  # A prediction-time terms object: the Cox model matrix has no intercept, but
  # the packaged model does, so switch one on. Keep the fitted terms rather than
  # rebuilding from labels: their "predvars" carry the training knots of
  # data-dependent bases (ns(), poly(), ...), which would otherwise be
  # recomputed from newdata.
  pred_terms <- delete.response(fit$terms)
  if (!length(attr(pred_terms, "term.labels")))
    stop("The Cox model has no covariates.", call. = FALSE)
  attr(pred_terms, "intercept") <- 1L
  pred_terms <- .strip_env(pred_terms)

  cox <- list(
    coefficients = coef(fit),
    vcov         = stats::vcov(fit),
    X            = fit$x,
    time         = as.numeric(sy[, "time"]),
    status       = as.numeric(sy[, "status"]),
    n            = nrow(sy),
    events       = sum(sy[, "status"]),
    pred_terms   = pred_terms,
    contrasts    = fit$contrasts,
    xlevels      = fit$xlevels,
    ties         = ties
  )
  if (!is.null(time))
    cox$horizons <- lapply(time, function(t) .cox_augment(cox, t))
  if (!isTRUE(model))
    cox[c("X", "time", "status")] <- NULL

  structure(
    list(
      posterior = NULL,          # undefined until a horizon is chosen
      cox       = cox,
      prior      = prior,
      formula    = .strip_env(formula),
      call       = cl,
      model      = if (isTRUE(model)) fit$model else NULL,
      fit_method = paste0("coxph_", ties)
    ),
    class = "bpm_fit"
  )
}

# TRUE if the fit is a Cox fit (no horizon-free posterior).
.is_cox <- function(object) !is.null(object$cox)
