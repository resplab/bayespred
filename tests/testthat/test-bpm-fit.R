test_that("bpm_fit() returns a bpm_fit object with expected top-level fields", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  expect_s3_class(fit, "bpm_fit")
  expected <- c("posterior", "prior", "formula", "call", "model", "fit_method")
  expect_true(all(expected %in% names(fit)))
})

test_that("bpm_fit()$posterior is a bpm object with expected fields", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  post <- fit$posterior
  expect_s3_class(post, "bpm")
  expected_post <- c("coefficients", "vcov", "family", "terms", "contrasts", "xlevels")
  expect_true(all(expected_post %in% names(post)))
})

test_that("bpm_posterior() returns the bpm object from bpm_fit", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  post <- bpm_posterior(fit)
  expect_s3_class(post, "bpm")
  expect_identical(post, fit$posterior)
})

test_that("flat prior: point estimates match glm()", {
  fit_bpm <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  fit_glm <- glm(y ~ x1 + x2, data = toy, family = binomial())
  expect_equal(coef(fit_bpm), coef(fit_glm), tolerance = 1e-6)
})

test_that("flat prior: vcov matches glm()", {
  fit_bpm <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  fit_glm <- glm(y ~ x1 + x2, data = toy, family = binomial())
  expect_equal(vcov(fit_bpm), vcov(fit_glm), tolerance = 1e-5)
})

test_that("jeffreys prior: converges and returns named coefs", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("jeffreys"))
  expect_s3_class(fit, "bpm_fit")
  expect_false(anyNA(coef(fit)))
  expect_named(coef(fit), c("(Intercept)", "x1", "x2"))
})

test_that("log_f prior: converges and returns named coefs", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("log_f", m = 2))
  expect_s3_class(fit, "bpm_fit")
  expect_false(anyNA(coef(fit)))
})

test_that("log_f prior: larger m shrinks slopes more toward 0", {
  fit_m1 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("log_f", m = 1))
  fit_m5 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("log_f", m = 5))
  expect_true(sum(coef(fit_m5)[-1]^2) <= sum(coef(fit_m1)[-1]^2))
})

test_that("ridge prior: converges and returns named coefs", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("ridge"))
  expect_s3_class(fit, "bpm_fit")
  expect_false(anyNA(coef(fit)))
  expect_named(coef(fit), c("(Intercept)", "x1", "x2"))
})

test_that("vcov is symmetric and positive definite for all priors", {
  priors <- list(bpm_prior("flat"), bpm_prior("jeffreys"), bpm_prior("log_f", m = 2), bpm_prior("ridge"))
  for (pr in priors) {
    fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = pr)
    V   <- vcov(fit)
    expect_equal(V, t(V), tolerance = 1e-10)
    expect_true(all(eigen(V, only.values = TRUE)$values > 0))
  }
})

test_that("bpm_fit() errors on unsupported family", {
  expect_error(bpm_fit(y ~ x1, data = toy, family = gaussian()),       "logit")
  expect_error(bpm_fit(y ~ x1, data = toy, family = binomial("probit")), "logit")
})

test_that("bpm_fit() errors when prior is not a bpm_prior", {
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = list(type = "flat")), "`prior`")
})

test_that("model = FALSE omits the model frame", {
  fit <- bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("flat"), model = FALSE)
  expect_null(fit$model)
})

test_that("fit_method tag is set correctly for each prior", {
  expect_equal(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("flat"))$fit_method,     "glm")
  expect_equal(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("jeffreys"))$fit_method, "brglmFit")
  expect_equal(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("log_f"))$fit_method,    "data_augmentation")
  expect_equal(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("ridge"))$fit_method,   "mgcv_ridge")
})

test_that("coef() and vcov() on bpm object match those on bpm_fit object", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  post <- bpm_posterior(fit)
  expect_equal(coef(post),  coef(fit))
  expect_equal(vcov(post),  vcov(fit))
})

test_that("predict.bpm() gives same result as predict.bpm_fit() for new data", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  post <- bpm_posterior(fit)
  expect_equal(predict(post, new1), predict(fit, new1))
})

test_that("predict.bpm() errors when newdata is missing", {
  post <- bpm_posterior(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("flat")))
  expect_error(predict(post), "newdata")
})

test_that("a two-level factor or logical response gives the same fit as 0/1", {
  d    <- toy
  d$yf <- factor(d$y, levels = 0:1, labels = c("no", "yes"))
  d$yl <- d$y == 1
  for (pr in c("flat", "jeffreys", "log_f", "ridge")) {
    f01 <- bpm_fit(y  ~ x1 + x2, data = d, family = "binomial", prior = pr)
    ff  <- bpm_fit(yf ~ x1 + x2, data = d, family = "binomial", prior = pr)
    fl  <- bpm_fit(yl ~ x1 + x2, data = d, family = "binomial", prior = pr)
    expect_equal(coef(ff), coef(f01), label = pr)
    expect_equal(vcov(ff), vcov(f01), label = pr)
    expect_equal(coef(fl), coef(f01), label = pr)
  }
  expect_output(print(ff), "events")
  expect_no_error(summary(ff))
  expect_equal(bpm_likelihood(ff)$coefficients, bpm_likelihood(f01)$coefficients)
})

test_that("a factor response with more than two levels is an error", {
  d    <- toy
  d$y3 <- factor(sample(c("a", "b", "c"), nrow(d), replace = TRUE))
  expect_error(bpm_fit(y3 ~ x1, data = d, family = "binomial", prior = "flat"),
               "two levels")
})
