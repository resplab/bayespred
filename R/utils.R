# Declare stats imports so R CMD CHECK does not flag undefined globals.
#' @importFrom stats binomial coef delete.response glm.fit median model.frame model.matrix model.response na.omit na.pass pchisq plogis pnorm printCoefmat qnorm reformulate setNames terms vcov
NULL

# Gauss-Hermite quadrature nodes and weights (physicist convention).
# Uses eigendecomposition of the symmetric tridiagonal Jacobi matrix.
# Returns list(nodes, weights) satisfying:
#   integral f(x) exp(-x^2) dx ~= sum_k weights[k] * f(nodes[k])
# with sum(weights) = sqrt(pi).
.gh_nodes_weights <- function(K) {
  K <- as.integer(K)
  if (K == 1L) return(list(nodes = 0, weights = sqrt(pi)))
  e   <- sqrt(seq_len(K - 1L) / 2)
  J   <- matrix(0, K, K)
  idx <- seq_len(K - 1L)
  J[cbind(idx, idx + 1L)] <- e
  J[cbind(idx + 1L, idx)] <- e
  eig <- eigen(J, symmetric = TRUE)
  list(
    nodes   = eig$values,
    weights = sqrt(pi) * eig$vectors[1L, ]^2
  )
}

# Posterior mean of linkinv(eta) when eta ~ N(mu, sigma^2).
# Uses K-point Gauss-Hermite quadrature. Vectorised over mu and sigma.
# `linkinv` defaults to the logistic; pass family$linkinv for other links.
.pm_quadrature <- function(mu, sigma, K = 30L, linkinv = plogis) {
  gh  <- .gh_nodes_weights(K)
  xk  <- sqrt(2) * gh$nodes       # scaled nodes
  wk  <- gh$weights / sqrt(pi)    # normalised weights (sum to 1)
  # t_mat[i, k] = mu[i] + sigma[i] * xk[k]
  t_mat <- sweep(outer(sigma, xk, `*`), 1L, mu, `+`)
  as.numeric(linkinv(t_mat) %*% wk)
}

# MacKay (1992) closed-form approximation to the logistic-normal posterior mean.
# The sqrt(1 + pi sigma^2 / 8) factor comes from matching a probit to the
# logistic, so this has no counterpart for other links.
.pm_mackay <- function(mu, sigma) {
  as.numeric(plogis(mu / sqrt(1 + pi * sigma^2 / 8)))
}

# Apply cached self-projection coefficients.
.pm_projection <- function(X_new, beta_proj) {
  as.numeric(plogis(X_new %*% beta_proj))
}

# Reject anything reaching a `...` documented as unused. Without this, a typo or
# a stale argument name is absorbed silently: bpm_posterior(fit, tau = 365) would
# return the coefficients-only object exactly as if no horizon had been given,
# and the compatibility test downstream would run happily with one fewer df.
.no_dots <- function(..., .fn, .hint = "") {
  d <- list(...)
  if (!length(d)) return(invisible(NULL))
  nm <- names(d)
  nm <- if (is.null(nm)) rep("", length(d)) else nm
  lab <- ifelse(nzchar(nm), nm, "<unnamed>")
  stop("Unused argument", if (length(d) > 1L) "s" else "", " passed to ",
       .fn, "(): ", paste(lab, collapse = ", "),
       ".", .hint, call. = FALSE)
}

# A formula or terms object keeps the environment it was created in, and saving
# the object serialises that environment. Inside bpm_fit() that environment holds
# the development data, so a "data-free" bpm would silently carry it.
# globalenv() is never serialised and still reaches attached packages (ns(),
# poly(), ...) -- the same as any model fitted at top level. Not baseenv(): its
# parent is the empty environment, so non-base functions would not resolve.
.strip_env <- function(x) {
  if (!is.null(x)) environment(x) <- globalenv()
  x
}

# The same problem for family objects: binomial(link = "cloglog") leaves `link`
# as an unforced promise whose environment is the calling frame, which the
# family's closures then keep alive. Rebuilding via do.call() evaluated in
# baseenv() yields an equivalent family with nothing local attached.
.clean_family <- function(fam) {
  if (is.null(fam)) return(NULL)
  ctor <- get0(fam$family, envir = asNamespace("stats"), mode = "function")
  if (is.null(ctor) || !is.character(fam$link)) return(fam)
  do.call(ctor, list(link = fam$link), envir = baseenv())
}

# Validate prediction horizons; `single = TRUE` demands exactly one.
.check_horizons <- function(time, single = FALSE) {
  ok <- is.numeric(time) && length(time) >= 1L && !anyNA(time) &&
        all(is.finite(time)) && all(time > 0)
  if (single && length(time) != 1L) ok <- FALSE
  if (!ok)
    stop("`time` must be ", if (single) "a single positive number"
         else "a vector of positive numbers", ".", call. = FALSE)
  if (anyDuplicated(time))
    stop("`time` contains duplicated horizons.", call. = FALSE)
  as.numeric(time)
}

# Binary response as 0/1, the way glm() reads it: for a factor the first level
# is the non-event. Every backend then sees the same y -- log-F augmentation in
# particular appends 0/1 pseudo-responses, which a factor cannot be joined to.
.as_binary01 <- function(y) {
  if (is.factor(y)) {
    if (nlevels(y) != 2L)
      stop("A factor response must have exactly two levels (found ",
           nlevels(y), "). Use droplevels() or recode it.", call. = FALSE)
    return(as.numeric(y != levels(y)[1L]))
  }
  if (is.logical(y)) return(as.numeric(y))
  y
}

# Model frame of new data. A number in development that is now a category would give
# a dummy variable in its place, and wrong risks without any warning.
.new_frame <- function(tt, data, xlev, na.action = na.omit) {
  mf  <- model.frame(tt, data, xlev = xlev, na.action = na.action)
  was <- attr(tt, "dataClasses")
  for (v in intersect(names(was), names(mf))) {
    if (was[[v]] %in% c("numeric", "logical") &&
        (is.factor(mf[[v]]) || is.character(mf[[v]])))
      stop("`", v, "` was a number when the model was developed but is ",
           if (is.factor(mf[[v]])) "a factor" else "text", " in the new data.",
           call. = FALSE)
    # 0/1 and FALSE/TRUE mean the same
    if (was[[v]] == "numeric" && is.logical(mf[[v]])) mf[[v]] <- as.numeric(mf[[v]])
    if (was[[v]] == "logical" && is.numeric(mf[[v]])) {
      if (!all(mf[[v]] %in% c(0, 1, NA)))
        stop("`", v, "` was TRUE/FALSE when the model was developed but has other numbers than ",
             "0 and 1 in the new data.", call. = FALSE)
      mf[[v]] <- mf[[v]] == 1
    }
  }
  mf
}

# Extract factor levels from a model frame (mirrors stats:::.getXlevels).
.get_xlevels <- function(terms_obj, mf) {
  # Named as model.frame() names its columns, also for long terms. The outcome is
  # not a predictor, and predict() would complain that it is not in the new data.
  vars <- vapply(as.list(attr(terms_obj, "variables"))[-1L], function(v)
    paste(deparse(v, width.cutoff = 500L), collapse = " "), "")
  if (attr(terms_obj, "response") > 0L) vars <- vars[-attr(terms_obj, "response")]
  xlev <- lapply(vars, function(v) {
    col <- mf[[v]]
    # model.matrix() turns text into a factor, so its levels must be kept too
    if (is.character(col)) levels(as.factor(col)) else levels(col)
  })
  names(xlev) <- vars
  xlev[!vapply(xlev, is.null, NA)]
}
