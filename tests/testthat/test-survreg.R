skip_if_not_installed("survival")
library(survival)

BETA <- c(0.8, -0.5); LAM <- 0.08; HORIZON <- 4

# Exponential proportional hazards.
sim_exp <- function(n, lam = LAM, beta = BETA) {
  X  <- cbind(x1 = rnorm(n), x2 = rnorm(n))
  te <- rexp(n, rate = lam * exp(as.numeric(X %*% beta)))
  tc <- rexp(n, 0.05)
  data.frame(time = pmin(te, tc), status = as.numeric(te <= tc),
             x1 = X[, 1], x2 = X[, 2])
}
# Weibull proportional hazards, shape k, scale b.
sim_wb <- function(n, k = 1.5, b = 12, beta = BETA) {
  X  <- cbind(x1 = rnorm(n), x2 = rnorm(n))
  te <- b * (-log(runif(n)) * exp(-as.numeric(X %*% beta)))^(1 / k)
  tc <- rexp(n, 0.03)
  data.frame(time = pmin(te, tc), status = as.numeric(te <= tc),
             x1 = X[, 1], x2 = X[, 2])
}

set.seed(77)
dexp <- sim_exp(2000)

test_that("bpm_fit routes parametric families to survreg", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp,
              family = "exponential", prior = bpm_prior("flat"))
  expect_s3_class(f, "bpm_fit")
  expect_null(f$posterior)
  expect_equal(f$fit_method, "survreg_exponential")
})

test_that("only the flat prior is available for parametric survival", {
  expect_error(bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp,
                      family = "weibull", prior = bpm_prior("log_f", m = 2)),
               "only .*flat")
})

test_that("exponential recovers the PH parameters", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp,
              family = "exponential", prior = bpm_prior("flat"))
  m <- bpm_posterior(f, time = HORIZON)

  expect_equal(names(coef(m)), c("(Intercept)", "x1", "x2"))
  expect_equal(m$family$link, "cloglog")
  # log H0(time) = log(lambda * time); beta_PH = -gamma
  expect_equal(unname(coef(m)[1]), log(LAM * HORIZON), tolerance = 0.15)
  expect_equal(unname(coef(m)[-1]), BETA, tolerance = 0.15)
})

test_that("exponential: Sigma_plus does not depend on time", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp,
              family = "exponential", prior = bpm_prior("flat"))
  a <- bpm_posterior(f, time = 1); b <- bpm_posterior(f, time = 25)
  expect_equal(a$vcov, b$vcov)                       # J = -I, no time anywhere
  expect_equal(coef(a)[-1], coef(b)[-1])
  expect_equal(unname(coef(b)[1] - coef(a)[1]), log(25))
})

test_that("exponential: the compatibility test is horizon-invariant", {
  set.seed(78)
  a <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_exp(1500),
              family = "exponential", prior = bpm_prior("flat"))
  b <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_exp(1200),
              family = "exponential", prior = bpm_prior("flat"))
  # log time cancels in the difference and never enters the covariance
  t1 <- bpm_check(bpm_posterior(a, time = 1),  bpm_likelihood(b, time = 1))$statistic
  t2 <- bpm_check(bpm_posterior(a, time = 30), bpm_likelihood(b, time = 30))$statistic
  expect_equal(t1, t2)
})

test_that("the link follows the error distribution", {
  set.seed(79)
  d <- sim_wb(800)
  lk <- c(weibull = "cloglog", lognormal = "probit", loglogistic = "logit")
  for (ds in names(lk)) {
    m <- bpm_posterior(bpm_fit(Surv(time, status) ~ x1 + x2, data = d,
                          family = ds, prior = bpm_prior("flat")), time = HORIZON)
    expect_equal(m$family$link, unname(lk[ds]), info = ds)
    expect_equal(m$dist, ds)
    p <- predict(m, data.frame(x1 = c(-1, 1), x2 = c(0, 0)), method = "pe")
    expect_true(all(p > 0 & p < 1), info = ds)
  }
})

test_that("predicted risk matches the survreg survival curve", {
  set.seed(80)
  d  <- sim_wb(1500)
  nd <- data.frame(x1 = c(-1, 0, 1), x2 = c(0.5, 0, -0.5))
  for (ds in c("exponential", "weibull", "lognormal", "loglogistic")) {
    sr <- survreg(Surv(time, status) ~ x1 + x2, data = d, dist = ds)
    m  <- bpm_posterior(bpm_fit(Surv(time, status) ~ x1 + x2, data = d,
                           family = ds, prior = bpm_prior("flat")), time = HORIZON)
    # Invert through survreg itself: the time at which the fitted distribution
    # reaches our predicted risk must be time. predict.survreg() returns one
    # column per requested p, so the diagonal is the row-matched answer.
    q  <- predict(sr, newdata = nd, type = "quantile",
                  p = predict(m, nd, method = "pe"))
    expect_equal(diag(as.matrix(q)), rep(HORIZON, nrow(nd)),
                 tolerance = 1e-6, info = ds)
  }
})

test_that("bpm_posterior() with no time gives the coefficients-only object", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp,
              family = "exponential", prior = bpm_prior("flat"))
  m <- bpm_posterior(f)
  expect_s3_class(m, "bpm_lp")
  expect_null(m$family)
  expect_equal(names(coef(m)), c("x1", "x2"))
  expect_equal(coef(m), coef(bpm_posterior(f, time = HORIZON))[-1])
  expect_error(predict(m, data.frame(x1 = 0.4, x2 = 0.1), type = "response"),
               "no baseline hazard")
  expect_equal(coef(f), coef(m))            # bpm_fit methods use the lp block
})

test_that("Sigma_plus for weibull agrees with the sampling distribution", {
  skip_on_cran()
  set.seed(81)
  R <- 800; N <- 4000
  out <- lapply(seq_len(R), function(i) {
    f <- tryCatch(bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_wb(N),
                         family = "weibull", prior = bpm_prior("flat")),
                  error = function(e) NULL)
    if (is.null(f)) return(NULL)
    m <- tryCatch(bpm_posterior(f, time = HORIZON), error = function(e) NULL)
    if (is.null(m)) NULL else list(b = coef(m), V = m$vcov)
  })
  out <- Filter(Negate(is.null), out)
  expect_gt(length(out), 0.9 * R)

  mc  <- stats::cov(t(vapply(out, `[[`, numeric(3), "b")))
  ana <- Reduce(`+`, lapply(out, `[[`, "V")) / length(out)
  msg <- paste(utils::capture.output(print(round(ana / mc, 3))), collapse = "\n")

  expect_true(all(abs(diag(ana) / diag(mc) - 1) < 0.15), info = msg)
  expect_lt(max(abs(cov2cor(ana)[upper.tri(ana)] -
                      cov2cor(mc)[upper.tri(mc)])), 0.1)

  # and the packaged intercept is unbiased for k*log(time/b)
  expect_equal(mean(vapply(out, function(o) o$b[[1]], 0)),
               1.5 * log(HORIZON / 12), tolerance = 0.02)
})

test_that("a survreg fit stores no individual-level data", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dexp, family = "weibull",
              prior = bpm_prior("flat"), model = FALSE)
  expect_null(f$model)
  expect_named(f$survreg$fit, c("coefficients", "scale", "vcov"))
  expect_identical(environment(bpm_posterior(f, time = HORIZON)$terms), globalenv())
  expect_no_error(bpm_posterior(f, time = 2 * HORIZON))   # any horizon, no data
})

test_that("spline terms keep their training knots at prediction time", {
  skip_if_not_installed("splines")
  f  <- bpm_fit(Surv(time, status) ~ splines::ns(x1, 3) + x2, data = dexp,
               family = "weibull", prior = bpm_prior("flat"))
  sr <- survreg(Surv(time, status) ~ splines::ns(x1, 3) + x2, data = dexp,
                dist = "weibull")
  nd <- data.frame(x1 = c(-1, 0, 1.5), x2 = c(0, 0.2, -0.4))
  # bpm slopes are -gamma/sigma; survreg's lp is mu + gamma'x
  lp_sr <- unname(predict(sr, nd, type = "lp"))
  expect_equal(predict(bpm_posterior(f), nd), -(lp_sr - coef(sr)[[1]]) / sr$scale)
})
