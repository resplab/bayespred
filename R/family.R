# Family resolution.
#
# `family` is the single axis naming the model, as in glmnet: a string, or a
# stats family object for the binary case. The response type is not sufficient
# on its own -- a Surv() outcome could be Cox, Weibull, lognormal and so on --
# so the family must be given explicitly and is checked against the response.

BPM_FAMILIES <- c("binomial", "cox",
                  "exponential", "weibull", "lognormal", "loglogistic")

# Distributions fitted by survival::survreg(), and the link each induces on the
# risk at a fixed horizon. For a location-scale AFT with error CDF F,
#   pi(t | x) = F( (log t - mu - gamma'x) / sigma )
# so F^-1(pi) is linear in x and F^-1 is the link.
BPM_SURVREG <- c("exponential", "weibull", "lognormal", "loglogistic")

.survreg_link <- function(dist) {
  switch(dist,
    exponential = ,
    weibull     = binomial(link = "cloglog"),   # Gumbel(min) errors
    lognormal   = binomial(link = "probit"),    # Gaussian errors
    loglogistic = binomial(link = "logit"),     # logistic errors
    stop("No link defined for dist = \"", dist, "\".", call. = FALSE)
  )
}

# Returns list(kind, family, dist): `kind` selects the fitting engine,
# `family` is the stats family for the GLM path, `dist` the survreg dist.
.resolve_family <- function(family, y) {
  is_surv <- inherits(y, "Surv")

  if (is.character(family)) {
    if (length(family) != 1L)
      stop("`family` must be a single string.", call. = FALSE)
    if (!family %in% BPM_FAMILIES)
      stop("Unknown family \"", family, "\". Choose one of ",
           paste0("\"", BPM_FAMILIES, "\"", collapse = ", "),
           ", or supply a family object.", call. = FALSE)

    if (identical(family, "binomial")) {
      if (is_surv)
        stop("family = \"binomial\" was given but the response is a Surv() ",
             "object. Use \"cox\" or a parametric survival family.",
             call. = FALSE)
      return(list(kind = "glm", family = binomial(link = "logit"), dist = NULL))
    }

    if (!is_surv)
      stop("family = \"", family, "\" requires a Surv() response.",
           call. = FALSE)
    if (identical(family, "cox"))
      return(list(kind = "cox", family = NULL, dist = NULL))
    return(list(kind = "survreg", family = NULL, dist = family))
  }

  if (inherits(family, "family")) {
    if (is_surv)
      stop("A Surv() response needs a survival family: one of ",
           paste0("\"", setdiff(BPM_FAMILIES, "binomial"), "\"",
                  collapse = ", "), ".", call. = FALSE)
    if (!identical(family$family, "binomial") ||
        !identical(family$link, "logit"))
      stop("bayespred supports only `binomial(link = 'logit')`.",
           call. = FALSE)
    return(list(kind = "glm", family = family, dist = NULL))
  }

  stop("`family` must be a family object or one of ",
       paste0("\"", BPM_FAMILIES, "\"", collapse = ", "), ".", call. = FALSE)
}
