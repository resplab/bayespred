test_that("prior constructors return correct S3 classes", {
  expect_s3_class(flat(),        c("prior_flat",     "bpm_prior"))
  expect_s3_class(jeffreys(),    c("prior_jeffreys", "bpm_prior"))
  expect_s3_class(log_f(),       c("prior_logf",     "bpm_prior"))
  expect_s3_class(log_f(m = 1), c("prior_logf",     "bpm_prior"))
  expect_s3_class(bayes_ridge(),      c("prior_ridge",   "bpm_prior"))
})

test_that("log_f validates m", {
  expect_error(log_f(m = 0),   "`m`")
  expect_error(log_f(m = -1),  "`m`")
  expect_error(log_f(m = "a"), "`m`")
  expect_no_error(log_f(m = 0.5))
  expect_no_error(log_f(m = 10))
})

test_that("log_f stores m on the object", {
  expect_equal(log_f(m = 3)$m, 3)
  expect_equal(log_f()$m, 2)
})

test_that("print.bpm_prior runs without error", {
  expect_output(print(flat()),     "flat")
  expect_output(print(jeffreys()), "Jeffreys")
  expect_output(print(log_f(2)),   "log-F")
  expect_output(print(bayes_ridge()),   "Ridge")
})

test_that("priors can be given as strings", {
  expect_equal(.as_prior("flat"),     flat())
  expect_equal(.as_prior("jeffreys"), jeffreys())
  expect_equal(.as_prior("log_f"),    log_f())
  expect_equal(.as_prior("logf"),     log_f())
  expect_equal(.as_prior("ridge"),    bayes_ridge())
  expect_equal(.as_prior("bayes_ridge"), bayes_ridge())
  expect_warning(expect_equal(bridge(), bayes_ridge()), "deprecated")
})

test_that(".as_prior passes prior objects through unchanged", {
  p <- log_f(m = 5)
  expect_identical(.as_prior(p), p)
})

test_that(".as_prior rejects bad input", {
  expect_error(.as_prior("gaussian"), "Unknown prior")
  expect_error(.as_prior(42),         "must be created by")
  expect_error(.as_prior(c("flat", "ridge")), "must be created by")
})

test_that("bpm_fit accepts a string prior", {
  by_string <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = "jeffreys")
  by_object <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = jeffreys())
  expect_equal(coef(by_string), coef(by_object))
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = "nope"), "Unknown prior")
})

test_that("bayes_ridge() stores the prior it used, and that prior reproduces the fit", {
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bayes_ridge())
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
  expect_null(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = flat())$prior_fitted)
})

test_that("the default prior is bayes_ridge()", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial")
  expect_s3_class(fit$prior, "prior_ridge")
})

test_that("a prior masked by another package gives a helpful error", {
  fake <- new.env()
  fake$flat <- function() list(type = "not ours")
  attach(fake, name = "package:fakepkg", warn.conflicts = FALSE)
  on.exit(detach("package:fakepkg", character.only = TRUE))
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = fake$flat()),
               "flat\\(\\) is currently masked by package:fakepkg.*bayespred::flat")
  expect_s3_class(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = "flat")$prior,
                  "prior_flat")
})
