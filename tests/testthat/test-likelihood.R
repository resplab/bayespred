# likelihood(): the data's contribution, independent of the prior.
# Default: second-order expansion of the log-likelihood at the fitted
# coefficients, from quantities stored by bpm_fit(). refit = TRUE: unpenalised
# refit (the old behaviour).

test_that("flat prior: likelihood() returns the posterior on both routes", {
  f <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = flat())
  for (rf in c(FALSE, TRUE)) {
    lk <- likelihood(f, refit = rf)
    expect_equal(lk$coefficients, coef(f))
    expect_equal(lk$vcov, vcov(f))
  }
})

test_that("the summary carries no prior: log-F curvature and score add back exactly", {
  m <- 2
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = log_f(m = m))
  lk <- likelihood(f)
  b <- coef(f); p <- plogis(b)
  slope <- names(b) != "(Intercept)"
  # log-F(m) prior on each slope: log density (m/2) b - m log(1 + e^b)
  prior_curv  <- diag(ifelse(slope, m * p * (1 - p), 0))
  prior_score <- ifelse(slope, m / 2 - m * p, 0)
  # likelihood curvature + prior curvature = posterior precision
  expect_equal(unname(lk$precision + prior_curv), unname(solve(vcov(f))),
               tolerance = 1e-4)
  # at the posterior mode the two scores cancel
  expect_equal(unname(lk$score), unname(-prior_score), tolerance = 1e-4)
  expect_equal(lk$at, coef(f))
})

test_that("with plenty of data the summary agrees with the unpenalised MLE", {
  set.seed(7); n <- 4000
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4))
  d$y <- rbinom(n, 1, plogis(-1 + 0.5 * d$x1 - 0.4 * d$x2))
  for (pr in c("ridge", "log_f", "jeffreys")) {
    f <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = pr)
    a <- likelihood(f)
    b <- likelihood(f, refit = TRUE)
    expect_equal(a$coefficients, b$coefficients, tolerance = 0.01, label = pr)
    expect_equal(a$vcov, b$vcov, tolerance = 0.02, label = pr)
  }
})

test_that("under separation the summary is finite while the refit is not", {
  set.seed(3); n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.15))
  d$y <- rbinom(n, 1, plogis(-1 + 0.5 * d$x1))
  d$y[d$x2 == 1] <- 0                       # no events when x2 = 1
  f  <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
  lk <- likelihood(f)
  expect_true(all(is.finite(lk$coefficients)))
  expect_true(all(is.finite(lk$vcov)))
  expect_gt(min(eigen(lk$precision, only.values = TRUE)$values), 0)
  expect_lt(sqrt(diag(lk$vcov))[["x2"]], 5)
  rf <- suppressWarnings(likelihood(f, refit = TRUE))
  expect_gt(sqrt(diag(rf$vcov))[["x2"]], 50)
})

test_that("the default needs no data; refit = TRUE then needs `data`", {
  f0 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bayes_ridge(),
               model = FALSE)
  f1 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bayes_ridge())
  expect_null(f0$model)
  expect_equal(likelihood(f0), likelihood(f1))
  expect_error(likelihood(f0, refit = TRUE), "No model frame")
  expect_equal(likelihood(f0, refit = TRUE, data = toy),
               likelihood(f1, refit = TRUE))
})

test_that("objects without a stored summary get it from the data, at the same point", {
  f   <- bpm_fit(y ~ x1 + grp, data = toy, family = "binomial", prior = log_f(m = 2))
  old <- f
  old$likelihood <- NULL
  expect_null(old$likelihood)
  expect_equal(likelihood(old), likelihood(f))
})

test_that("a predictor that does not vary gives the information form, with a warning", {
  d <- toy
  d$x3 <- 0
  f <- bpm_fit(y ~ x1 + x3, data = d, family = "binomial", prior = log_f(m = 2))
  expect_warning(lk <- likelihood(f), "singular")
  expect_null(lk$coefficients)
  expect_null(lk$vcov)
  expect_equal(unname(lk$precision[, "x3"]), rep(0, 3))
  expect_true(all(is.finite(lk$score)))
})

test_that("refit must be TRUE or FALSE", {
  f <- bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bayes_ridge())
  expect_error(likelihood(f, refit = NA), "TRUE or FALSE")
  expect_error(likelihood(f, refit = "yes"), "TRUE or FALSE")
})

# ---- hub side: likelihood() on a deployed bpm plus the prior it was fitted under

test_that("hub side: removing log-F from (coef, vcov) alone matches the site-side summary", {
  f   <- bpm_fit(y ~ x1 + x2 + grp, data = toy, family = "binomial", prior = log_f(m = 2))
  hub <- likelihood(posterior(f), prior = log_f(m = 2))
  site <- likelihood(f)
  expect_equal(hub$coefficients, site$coefficients, tolerance = 1e-6)
  expect_equal(hub$vcov, site$vcov, tolerance = 1e-6)
})

test_that("hub side: removing an mvnormal() prior matches the site-side summary", {
  nm <- c("(Intercept)", "x1", "x2")
  S  <- matrix(0.05, 3, 3, dimnames = list(nm, nm)); diag(S) <- c(0.4, 0.2, 0.2)
  pr <- mvnormal(setNames(c(-0.3, 0.4, -0.2), nm), S)
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = pr)
  hub <- likelihood(posterior(f), prior = pr)
  expect_equal(hub$coefficients, likelihood(f)$coefficients, tolerance = 1e-10)
  expect_equal(hub$vcov, likelihood(f)$vcov, tolerance = 1e-10)
})

test_that("hub side: under separation the summary is finite", {
  set.seed(3); n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.15))
  d$y <- rbinom(n, 1, plogis(-1 + 0.5 * d$x1)); d$y[d$x2 == 1] <- 0
  f  <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = log_f(m = 2))
  lk <- likelihood(posterior(f), prior = log_f(m = 2))
  expect_true(all(is.finite(lk$coefficients)))
  expect_lt(sqrt(diag(lk$vcov))[["x2"]], 5)
})

test_that("hub side: flat passes through; ridge, Jeffreys and a missing prior are errors", {
  f0 <- bpm_fit(y ~ x1, data = toy, family = "binomial", prior = flat())
  expect_equal(likelihood(posterior(f0), prior = flat())$coefficients, coef(f0))
  f <- bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bayes_ridge())
  expect_error(likelihood(posterior(f)), "Give the prior")
  expect_error(likelihood(posterior(f), prior = bayes_ridge()), "cannot be removed")
  expect_error(likelihood(posterior(f), prior = jeffreys()), "cannot be removed")
  pr <- mvnormal(c("(Intercept)" = 0, x2 = 0), diag(2))
  expect_error(likelihood(posterior(f), prior = pr), "does not match")
})

test_that("hub side: a covariance that is not the fit's own is caught", {
  f <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = log_f(m = 50))
  m <- posterior(f)
  m$vcov <- m$vcov * 20                     # e.g. an inflated / robust covariance
  expect_error(likelihood(m, prior = log_f(m = 50)), "not positive definite")
})
