toy_b <- local({
  set.seed(3)
  d <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
  d$y <- rbinom(300, 1, plogis(-0.5 + d$x1 - 0.4 * d$x2)); d
})

test_that("family is required", {
  expect_error(bpm_fit(y ~ x1, data = toy_b), "`family` is required")
})

test_that("\"binomial\" and binomial(logit) agree", {
  a <- bpm_fit(y ~ x1 + x2, data = toy_b, family = "binomial", prior = bpm_prior("flat"))
  b <- bpm_fit(y ~ x1 + x2, data = toy_b, family = binomial(link = "logit"),
              prior = bpm_prior("flat"))
  expect_equal(coef(a), coef(b))
  expect_equal(vcov(a), vcov(b))
})

test_that("family is checked against the response", {
  skip_if_not_installed("survival")
  d <- data.frame(time = rexp(60), status = rbinom(60, 1, .7), x1 = rnorm(60))
  expect_error(bpm_fit(survival::Surv(time, status) ~ x1, data = d,
                      family = "binomial", prior = bpm_prior("flat")),
               "response is a Surv")
  expect_error(bpm_fit(y ~ x1, data = toy_b, family = "cox", prior = bpm_prior("flat")),
               "requires a Surv")
  expect_error(bpm_fit(survival::Surv(time, status) ~ x1, data = d,
                      family = binomial(), prior = bpm_prior("flat")),
               "needs a survival family")
})

test_that("bpm_posterior() and bpm_likelihood() reject stray arguments", {
  f <- bpm_fit(y ~ x1, data = toy_b, family = "binomial", prior = bpm_prior("flat"))
  # `tau` was the old name for `time`; it must not be swallowed by `...`
  expect_error(bpm_posterior(f, tau = 5),   "Unused argument.*tau")
  expect_error(bpm_likelihood(f, tau = 5),  "Unused argument.*tau")
  expect_error(bpm_posterior(f, horizon = 5), "Unused argument.*horizon")
  # A bare second argument matches `time` positionally, so it reaches the
  # survival-only check rather than the dots guard.
  expect_error(bpm_posterior(f, 5), "only to survival fits")
  expect_no_error(bpm_posterior(f))
})

test_that("unknown families are rejected", {
  expect_error(bpm_fit(y ~ x1, data = toy_b, family = "poisson", prior = bpm_prior("flat")),
               "Unknown family")
  expect_error(bpm_fit(y ~ x1, data = toy_b, family = 42, prior = bpm_prior("flat")),
               "must be a family object")
  expect_error(bpm_fit(y ~ x1, data = toy_b, family = c("binomial", "cox"),
                      prior = bpm_prior("flat")), "single string")
})
