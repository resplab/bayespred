test_that("prior constructors return correct S3 classes", {
  expect_s3_class(bpm_prior("flat"),        c("prior_flat",     "bpm_prior"))
  expect_s3_class(bpm_prior("jeffreys"),    c("prior_jeffreys", "bpm_prior"))
  expect_s3_class(bpm_prior("log_f"),       c("prior_logf",     "bpm_prior"))
  expect_s3_class(bpm_prior("log_f", m = 1), c("prior_logf",     "bpm_prior"))
  expect_s3_class(bpm_prior("ridge"),      c("prior_ridge",   "bpm_prior"))
})

test_that("log_f validates m", {
  expect_error(bpm_prior("log_f", m = 0),   "`m`")
  expect_error(bpm_prior("log_f", m = -1),  "`m`")
  expect_error(bpm_prior("log_f", m = "a"), "`m`")
  expect_no_error(bpm_prior("log_f", m = 0.5))
  expect_no_error(bpm_prior("log_f", m = 10))
})

test_that("log_f stores m on the object", {
  expect_equal(bpm_prior("log_f", m = 3)$m, 3)
  expect_equal(bpm_prior("log_f")$m, 2)
})

test_that("print.bpm_prior runs without error", {
  expect_output(print(bpm_prior("flat")),     "flat")
  expect_output(print(bpm_prior("jeffreys")), "Jeffreys")
  expect_output(print(bpm_prior("log_f", 2)),   "log-F")
  expect_output(print(bpm_prior("ridge")),   "Ridge")
})

test_that("a name alone gives the default settings", {
  for (k in c("flat", "jeffreys", "log_f", "ridge"))
    expect_equal(.as_prior(k), bpm_prior(k))
  expect_equal(bpm_prior("log_f"), bpm_prior("log_f", m = 2))
  expect_equal(bpm_prior("log_f", 5), bpm_prior("log_f", m = 5))
})

test_that("a string can carry numeric settings", {
  five <- bpm_prior("log_f", m = 5)
  for (s in c("log_f(5)", "log_f(m = 5)", " log_f( m=5.0 ) ", "log_f(5L)"))
    expect_equal(.as_prior(s), five)
  expect_equal(.as_prior("log_f(0.5)")$m, 0.5)
  expect_equal(.as_prior("log_f()"), bpm_prior("log_f"))
  expect_equal(.as_prior("ridge()"), bpm_prior("ridge"))
  expect_equal(bpm_prior("log_f(5)"), five)
  a <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = "log_f(5)")
  b <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = five)
  expect_equal(coef(a), coef(b)); expect_equal(vcov(a), vcov(b))
})

test_that("a string is never run as code", {
  hit <- FALSE
  f <- function() { hit <<- TRUE; 2 }
  expect_error(.as_prior("log_f(f())"), "plain numbers")
  expect_error(.as_prior("f()"), "Unknown prior")
  expect_false(hit)
  for (s in c("log_f(m)", "log_f(1/2)", "log_f(NA)", "log_f(TRUE)",
              "log_f('2')", "log_f(, 2)", "log_f(--2)", "mvnormal(b, V)"))
    expect_error(.as_prior(s), "plain numbers", info = s)
  for (s in c("log_f(2", "log_f(2))", "log_f(2); 1", "(log_f)(2)", "bayespred::log_f(2)",
              "lasso(1)", "()", "(2)"))
    expect_error(.as_prior(s), "Unknown prior", info = s)
  expect_error(.as_prior("log_f(-1)"), "positive")
  expect_error(.as_prior("log_f(0)"), "positive")
  expect_error(.as_prior("log_f(Inf)"), "positive")
  expect_error(bpm_prior("log_f", m = Inf), "positive")
  expect_error(.as_prior("log_f(k = 2)"), "takes only `m`")
  expect_error(.as_prior("log_f(2, 3)"), "takes only `m`")
  expect_error(.as_prior("flat(2)"), "takes no settings")
  expect_error(bpm_prior("log_f(2)", m = 3), "not both")
})

test_that("wrong names and settings are refused", {
  expect_error(bpm_prior(), "Name the prior")
  expect_error(bpm_prior("lasso"), "Unknown prior \"lasso\". Choose from \"ridge\"", fixed = TRUE)
  expect_error(bpm_prior("flat", m = 2), "takes no settings")
  expect_error(bpm_prior("flat", 2), "takes no settings")
  expect_error(bpm_prior("log_f", k = 2), "takes only `m`")
  expect_error(bpm_prior("log_f", 2, 3), "takes only `m`")
  expect_error(bpm_prior("log_f", m = NA_real_), "`m` must be")
  expect_error(bpm_prior("mvnormal"), "mean and covariance")
})

test_that(".as_prior passes prior objects through unchanged", {
  p <- bpm_prior("log_f", m = 5)
  expect_identical(.as_prior(p), p)
})

test_that(".as_prior rejects bad input", {
  expect_error(.as_prior("gaussian"), "Unknown prior")
  expect_error(.as_prior(42),         "must be made with")
  expect_error(.as_prior(c("flat", "ridge")), "must be made with")
})

test_that("bpm_fit accepts a string prior", {
  by_string <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = "jeffreys")
  by_object <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("jeffreys"))
  expect_equal(coef(by_string), coef(by_object))
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = "nope"), "Unknown prior")
})

test_that("the ridge prior stores the prior it used, and that prior reproduces the fit", {
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("ridge"))
  pf <- f$prior_fitted
  expect_identical(pf$type, "ridge")
  expect_gt(pf$lambda, 0)
  expect_named(pf$precision, c("(Intercept)", "x1", "x2"))
  expect_equal(pf$precision[["(Intercept)"]], 0)
  expect_equal(unname(pf$precision[-1]), pf$lambda * unname(pf$scale)^2)
  # MAP under independent N(0, 1/precision) slopes and a flat intercept
  X <- model.matrix(~ x1 + x2, toy); y <- toy$y; P <- diag(pf$precision); b <- rep(0, 3)
  for (k in 1:50) {
    mu <- plogis(drop(X %*% b))
    b  <- b + solve(crossprod(X, mu * (1 - mu) * X) + P, crossprod(X, y - mu) - P %*% b)
  }
  expect_equal(unname(drop(b)), unname(coef(f)), tolerance = 1e-8)
  expect_null(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("flat"))$prior_fitted)
})

test_that("the default prior is the ridge prior", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial")
  expect_s3_class(fit$prior, "prior_ridge")
})
