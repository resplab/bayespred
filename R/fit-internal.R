# Internal per-prior fit functions.
# Each accepts the design matrix X (with or without an intercept column), binary response y,
# and family object; returns list(coefficients, vcov, fit_method, converged).
# vcov is on the original (unstandardised) predictor scale.

# Extract (X'WX)^{-1} from a glm.fit / brglm_fit result, exactly as
# summary.glm() does it: chol2inv of the upper-triangular R factor stored in
# the QR decomposition at the final IWLS iteration.
.vcov_from_fit <- function(fit, nms) {
  p1 <- seq_len(fit$rank)
  V  <- chol2inv(fit$qr$qr[p1, p1, drop = FALSE])
  dimnames(V) <- list(nms, nms)
  V
}

.check_collinear <- function(X) {
  q <- qr(X)
  if (q$rank < ncol(X))
    stop("The predictors are collinear: ",
         paste(colnames(X)[q$pivot[-seq_len(q$rank)]], collapse = ", "),
         " can be worked out from the others. Remove it, or use a prior that ",
         "shrinks, such as \"log_f\".", call. = FALSE)
}

.fit_flat <- function(X, y, family) {
  .check_collinear(X)
  fit <- glm.fit(X, y, family = family)
  list(
    coefficients = fit$coefficients,
    vcov         = .vcov_from_fit(fit, colnames(X)),
    fit_method   = "glm",
    converged    = isTRUE(fit$converged)
  )
}

.fit_jeffreys <- function(X, y, family) {
  .check_collinear(X)
  # Start from zero. brglm2's own starting values are near the maximum likelihood
  # estimates, which are infinite under separation, and from there it can run off.
  # Smaller steps are a second try.
  for (step in c(1, 0.2)) {
    fit <- withCallingHandlers(
      brglm2::brglm_fit(X, y, family = family, start = rep(0, ncol(X)),
                        control = brglm2::brglmControl(type = "AS_mean", slowit = step,
                                                       maxit = 1000)),
      # The caller warns, if both tries fail
      warning = function(w) if (grepl("did not converge", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning"))
    if (isTRUE(fit$converged)) break
  }
  list(
    coefficients = fit$coefficients,
    vcov         = .vcov_from_fit(fit, colnames(X)),
    fit_method   = "brglmFit",
    converged    = isTRUE(fit$converged)
  )
}

.fit_logf <- function(X, y, m, family) {
  p             <- ncol(X)
  intercept_col <- which(colnames(X) == "(Intercept)")
  slope_cols    <- setdiff(seq_len(p), intercept_col)
  n_slope       <- length(slope_cols)
  n_pseudo      <- 2L * n_slope

  X_pseudo <- matrix(0, n_pseudo, p, dimnames = list(NULL, colnames(X)))
  y_pseudo <- numeric(n_pseudo)
  w_pseudo <- rep(m / 2, n_pseudo)

  for (k in seq_len(n_slope)) {
    j <- slope_cols[k]
    X_pseudo[2L * k - 1L, j] <- 1; y_pseudo[2L * k - 1L] <- 1
    X_pseudo[2L * k,      j] <- 1; y_pseudo[2L * k]      <- 0
  }

  X_aug <- rbind(X, X_pseudo)
  y_aug <- c(y, y_pseudo)
  w_aug <- c(rep(1, length(y)), w_pseudo)

  # Non-integer weights (m/2 when m is odd) are intentional — suppress the
  # binomial "non-integer #successes" warning that glm.fit would otherwise emit.
  fit <- suppressWarnings(
    glm.fit(X_aug, y_aug, weights = w_aug, family = family)
  )

  # Laplace covariance at the converged mode: (X_aug' W X_aug)^{-1} with the
  # IRLS weights W evaluated at the final coefficients. On the augmented data
  # this equals the inverse of (X'WX + log-F prior curvature). glm.fit's stored
  # QR factor uses the weights from the last IRLS iteration, one step before
  # convergence, so it is used only as a fallback (e.g. rank deficiency).
  eta_hat <- drop(X_aug %*% fit$coefficients)
  w_hat   <- w_aug * family$mu.eta(eta_hat)^2 / family$variance(family$linkinv(eta_hat))
  V <- tryCatch(chol2inv(chol(crossprod(X_aug * sqrt(w_hat)))),
                error = function(e) NULL)
  if (is.null(V) || anyNA(V)) {
    V <- .vcov_from_fit(fit, colnames(X))
  } else {
    dimnames(V) <- list(colnames(X), colnames(X))
  }

  list(
    coefficients = fit$coefficients,
    vcov         = V,
    fit_method   = "data_augmentation",
    converged    = isTRUE(fit$converged)
  )
}

.fit_ridge <- function(X, y, family) {
  int    <- colnames(X) == "(Intercept)"
  Xs_raw <- X[, !int, drop = FALSE]

  if (ncol(Xs_raw) == 0L)
    return(.fit_flat(X, y, family))   # intercept-only: ridge collapses to flat

  if (ncol(X) == 1L)                 # mgcv cannot fit a single column
    stop("The ridge prior needs an intercept or more than one predictor. Use ",
         "another prior, such as \"log_f\".", call. = FALSE)

  # Without an intercept to absorb it, centring would change the model
  ctr <- if (any(int)) colMeans(Xs_raw) else 0 * Xs_raw[1L, ]
  names(ctr) <- colnames(Xs_raw)
  scl <- apply(Xs_raw, 2L, stats::sd)
  Xs  <- scale(Xs_raw, center = ctr, scale = scl)

  if (any(scl == 0))
    stop("These predictors do not vary, or are categories that nobody has: ",
         paste(names(scl)[scl == 0], collapse = ", "), ". Remove them, or use the ",
         "\"log_f\" prior.", call. = FALSE)

  p        <- ncol(Xs)
  S        <- diag(p)
  pen_list <- list(Xs = list(S))

  dat <- data.frame(y = y, Xs = I(Xs))
  fit <- mgcv::gam(
    if (any(int)) y ~ Xs else y ~ Xs - 1,
    data    = dat,
    family  = family,
    method  = "REML",
    paraPen = pen_list
  )

  beta_z <- coef(fit)
  V_z    <- vcov(fit, unconditional = TRUE)

  # Transform from standardised to original scale via delta method.
  # intercept = beta_z[1] - sum_j (center_j / scale_j) * beta_z[j+1]
  # slope_j   = beta_z[j+1] / scale_j
  D <- diag(1 / scl, nrow = length(scl))
  if (any(int)) D <- rbind(c(1, -ctr / scl), cbind(0, D))

  beta <- as.numeric(D %*% beta_z)
  V    <- D %*% V_z %*% t(D)

  nms         <- c(colnames(X)[int], colnames(Xs_raw))
  names(beta) <- nms
  dimnames(V) <- list(nms, nms)

  # The prior actually used, on the original scale: penalty sp * I on the
  # standardised slopes is N(0, 1/sp) per standardised slope, i.e. independent
  # N(0, 1 / (sp * scale_k^2)) per original-scale slope; intercept flat
  # (precision 0). Lets the same prior be reused elsewhere (e.g. a pooled model).
  sp <- unname(fit$sp)
  prior_fitted <- list(type = "ridge", lambda = sp, center = ctr, scale = scl,
                       precision = stats::setNames(c(0[any(int)], sp * scl^2), nms))

  list(
    coefficients = beta,
    vcov         = V,
    fit_method   = "mgcv_ridge",
    converged    = isTRUE(fit$converged),
    prior_fitted = prior_fitted
  )
}

# Multivariate normal prior N(m0, P0^-1) on all coefficients (logit link).
# Posterior mode by penalised IRLS (Newton on the log posterior, with step
# halving); the log posterior is strictly concave, so the mode exists and is
# unique even under separation. vcov is the Laplace covariance at the mode,
# (X'WX + P0)^-1. Coefficients are matched to the prior by name.
.fit_mvnormal <- function(X, y, prior, family, maxit = 100L, tol = 1e-10) {
  if (!identical(family$link, "logit"))
    stop("The multivariate normal prior is implemented for the logit link only.", call. = FALSE)
  nms   <- colnames(X)
  miss  <- setdiff(nms, names(prior$mean))
  extra <- setdiff(names(prior$mean), nms)
  if (length(miss) || length(extra))
    stop("The multivariate normal prior does not match the model's coefficients.",
         if (length(miss))  paste0(" Missing from the prior: ",
                                   paste(miss, collapse = ", "), "."),
         if (length(extra)) paste0(" Not in the model: ",
                                   paste(extra, collapse = ", "), "."),
         call. = FALSE)
  m0 <- as.vector(prior$mean[nms])
  P0 <- prior$precision[nms, nms, drop = FALSE]

  lpost <- function(b) {
    eta <- as.vector(X %*% b)
    d   <- b - m0
    sum(y * eta - .log1pexp(eta)) - 0.5 * sum(d * as.vector(P0 %*% d))
  }
  beta <- m0
  f0   <- lpost(beta)
  conv <- FALSE
  for (it in seq_len(maxit)) {
    mu   <- stats::plogis(as.vector(X %*% beta))
    H    <- crossprod(X, (mu * (1 - mu)) * X) + P0
    g    <- as.vector(crossprod(X, y - mu) - P0 %*% (beta - m0))
    step <- as.vector(solve(H, g))
    s    <- 1
    repeat {
      f1 <- lpost(beta + s * step)
      if (f1 >= f0 - 1e-12 * max(1, abs(f0)) || s < 1e-8) break
      s <- s / 2
    }
    beta <- beta + s * step
    f0   <- f1
    if (max(abs(s * step)) < tol * max(1, max(abs(beta)))) {
      conv <- TRUE
      break
    }
  }
  mu <- stats::plogis(as.vector(X %*% beta))
  H  <- crossprod(X, (mu * (1 - mu)) * X) + P0
  V  <- chol2inv(chol((H + t(H)) / 2))
  names(beta) <- nms
  dimnames(V) <- list(nms, nms)
  list(coefficients = beta, vcov = V, fit_method = "irls_mvnormal",
       converged = conv)
}

# log(1 + exp(x)) without overflow.
.log1pexp <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
