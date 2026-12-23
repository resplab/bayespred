nm <- c("(Intercept)", "x1")
mk <- function(b, v) {
  V <- diag(v); dimnames(V) <- list(nm, nm)
  list(coefficients = setNames(b, nm), vcov = V)
}

pri <- mk(c(-1.0, 0.5), c(0.01, 0.02))
loc <- mk(c(-0.8, 0.7), c(0.02, 0.03))

test_that("statistic uses the summed covariance", {
  # d = (0.2, 0.2); V = diag(0.03, 0.05)
  # T = 0.04/0.03 + 0.04/0.05 = 2.13333
  res <- bpm_check(bpm(pri$coefficients, pri$vcov), loc)
  expect_equal(res$statistic, 0.04 / 0.03 + 0.04 / 0.05)
  expect_equal(res$df, 2L)
  expect_equal(res$p.value, pchisq(res$statistic, 2, lower.tail = FALSE))
})

test_that("components sum to the total in both statistic and df", {
  set.seed(11)
  d <- data.frame(x1 = rnorm(400), x2 = rnorm(400), x3 = rnorm(400))
  d$y <- rbinom(400, 1, plogis(-1 + d$x1 - 0.4 * d$x2))
  f  <- bpm_fit(y ~ x1 + x2 + x3, data = d, family = "binomial", prior = bpm_prior("flat"))

  d2 <- data.frame(x1 = rnorm(400), x2 = rnorm(400), x3 = rnorm(400))
  d2$y <- rbinom(400, 1, plogis(-0.4 + 1.3 * d2$x1 - 0.4 * d2$x2))
  g  <- bpm_fit(y ~ x1 + x2 + x3, data = d2, family = "binomial", prior = bpm_prior("flat"))

  res <- bpm_check(f, g)
  expect_equal(sum(res$components$statistic), res$statistic)
  expect_equal(sum(res$components$df), res$df)
  expect_equal(res$components$component,
               c("Calibration-in-the-large", "Calibration slope", "Shape"))
  expect_equal(res$components$df, c(1L, 1L, 2L))
})

test_that("decomposition matches a hand calculation", {
  res <- bpm_check(bpm(pri$coefficients, pri$vcov), loc)
  expect_equal(res$components$statistic[1], 0.04 / 0.03)  # intercept
  expect_equal(res$components$statistic[2], 0.04 / 0.05)  # slope
  expect_equal(res$components$statistic[3], 0)            # shape, 0 df
  expect_equal(res$components$df, c(1L, 1L, 0L))
  expect_true(is.na(res$components$p.value[3]))
})

test_that("identical prior and local give a zero statistic", {
  res <- bpm_check(bpm(pri$coefficients, pri$vcov), pri)
  expect_equal(res$statistic, 0)
  expect_equal(res$p.value, 1)
})

test_that("an intercept shift loads on the intercept component", {
  set.seed(12)
  d <- data.frame(x1 = rnorm(3000))
  d$y <- rbinom(3000, 1, plogis(-1 + 0.8 * d$x1))
  f <- bpm_fit(y ~ x1, data = d, family = "binomial", prior = bpm_prior("flat"))

  s <- data.frame(x1 = rnorm(3000))
  s$y <- rbinom(3000, 1, plogis(0.6 + 0.8 * s$x1))   # intercept only
  g <- bpm_fit(y ~ x1, data = s, family = "binomial", prior = bpm_prior("flat"))

  res <- bpm_check(f, g)
  expect_lt(res$p.value, 0.001)
  expect_lt(res$components$p.value[1], 0.001)   # calibration-in-the-large
  expect_gt(res$components$p.value[2], 0.05)    # slope unaffected
})

test_that("Psi widens the metric and shrinks the statistic", {
  base  <- bpm_check(bpm(pri$coefficients, pri$vcov), loc)
  withP <- bpm_check(bpm(pri$coefficients, pri$vcov), loc, Psi = 0.05)
  expect_lt(withP$statistic, base$statistic)
  expect_equal(withP$components$statistic[1], 0.04 / (0.03 + 0.05))
  expect_equal(withP$components$statistic[2], base$components$statistic[2])

  full <- diag(c(0.05, 0)); dimnames(full) <- list(nm, nm)
  expect_equal(bpm_check(bpm(pri$coefficients, pri$vcov), loc, Psi = full)$statistic,
               withP$statistic)
})

test_that("a bpm object is refused as `local`", {
  m <- bpm(pri$coefficients, pri$vcov)
  expect_error(bpm_check(m, m), "double-counts")
})

test_that("bpm_fit as `local` uses the likelihood, not the posterior", {
  set.seed(13)
  d <- data.frame(x1 = rnorm(300))
  d$y <- rbinom(300, 1, plogis(-1 + 0.8 * d$x1))
  f <- bpm_fit(y ~ x1, data = d, family = "binomial", prior = bpm_prior("flat"))

  d2 <- data.frame(x1 = rnorm(300))
  d2$y <- rbinom(300, 1, plogis(-1 + 0.8 * d2$x1))
  g <- bpm_fit(y ~ x1, data = d2, family = "binomial", prior = bpm_prior("log_f", m = 2))   # non-flat prior

  expect_equal(bpm_check(f, g)$statistic,
               bpm_check(f, bpm_likelihood(g))$statistic)
  # and differs from what the (wrong) posterior route would give
  expect_false(isTRUE(all.equal(
    bpm_check(f, g)$statistic,
    bpm_check(f, unclass(bpm_posterior(g))[c("coefficients", "vcov")])$statistic)))
})

test_that("mismatched coefficient names are an error", {
  other <- mk(c(-0.8, 0.7), c(0.02, 0.03))
  names(other$coefficients) <- c("(Intercept)", "z1")
  expect_error(bpm_check(bpm(pri$coefficients, pri$vcov), other),
               "different coefficient names")
})

test_that("coefficients are aligned by name, not position", {
  shuffled <- loc
  shuffled$coefficients <- rev(shuffled$coefficients)
  shuffled$vcov <- shuffled$vcov[c(2, 1), c(2, 1)]
  expect_equal(bpm_check(bpm(pri$coefficients, pri$vcov), shuffled)$statistic,
               bpm_check(bpm(pri$coefficients, pri$vcov), loc)$statistic)
})

test_that("Psi is validated", {
  m <- bpm(pri$coefficients, pri$vcov)
  expect_error(bpm_check(m, loc, Psi = -1),           "non-negative")
  expect_error(bpm_check(m, loc, Psi = diag(3)),      "2 x 2")
  expect_error(bpm_check(m, loc, Psi = "a"),          "must be NULL")
})

test_that("print method runs", {
  expect_output(print(bpm_check(bpm(pri$coefficients, pri$vcov), loc)),
                "compatibility test")
})

test_that("p-values are approximately uniform under H0", {
  skip_on_cran()
  set.seed(20)
  b0 <- c("(Intercept)" = -1.0, x1 = 0.8)
  S0 <- diag(c(0.04, 0.04)); dimnames(S0) <- list(names(b0), names(b0))
  prior <- bpm(b0, S0, formula = ~ x1)

  R  <- chol(S0)
  ps <- replicate(200, {
    beta <- b0 + as.numeric(crossprod(R, rnorm(2)))   # draw from the prior
    d    <- data.frame(x1 = rnorm(800))
    d$y  <- rbinom(800, 1, plogis(beta[1] + beta[2] * d$x1))
    fit  <- bpm_fit(y ~ x1, data = d, family = "binomial", prior = bpm_prior("flat"))
    bpm_check(prior, fit)$p.value
  })

  expect_gt(mean(ps), 0.42)
  expect_lt(mean(ps), 0.58)
  expect_lt(mean(ps < 0.05), 0.11)
  expect_gt(mean(ps < 0.50), 0.38)
})
