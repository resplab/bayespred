# Critical: bpm_fit objects must survive saveRDS/readRDS and predict correctly
# using only base R (no mgcv or brglm2 needed after loading).

test_that("flat-prior bpm_fit survives save/reload and predicts identically", {
  fit         <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  pred_before <- predict(fit, new1)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(fit, tmp)
  pred_after <- predict(readRDS(tmp), new1)
  expect_equal(pred_before, pred_after)
})

test_that("bpm_project survives save/reload and predicts identically", {
  proj        <- bpm_project(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("log_f", m = 2)))
  pred_before <- predict(proj, new1)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(proj, tmp)
  pred_after <- predict(readRDS(tmp), new1)
  expect_equal(pred_before, pred_after)
})

test_that("ridge-prior bpm_fit survives save/reload and predicts identically", {
  fit        <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("ridge"))
  pred_before <- predict(fit, new1)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(fit, tmp)
  pred_after <- predict(readRDS(tmp), new1)
  expect_equal(pred_before, pred_after)
})

test_that("bpm_fit object stores no mgcv/brglm2 class objects", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("ridge"))
  # Check top-level and posterior-level for any gam/brglm class objects
  top_classes  <- unlist(lapply(fit, function(x) class(x)))
  post_classes <- unlist(lapply(fit$posterior, function(x) class(x)))
  expect_length(grep("gam|brglm", c(top_classes, post_classes), value = TRUE), 0L)
})

test_that("predict after reload works with factor predictor", {
  fit <- bpm_fit(y ~ x1 + grp, data = toy, family = "binomial", prior = bpm_prior("flat"))
  nd  <- data.frame(x1 = 0.2, grp = factor("B", levels = c("A", "B")))
  pred_before <- predict(fit, nd)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(fit, tmp)
  pred_after <- predict(readRDS(tmp), nd)
  expect_equal(pred_before, pred_after)
})

test_that("jeffreys-prior bpm_fit survives save/reload", {
  fit        <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("jeffreys"))
  pred_before <- predict(fit, new1)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(fit, tmp)
  pred_after <- predict(readRDS(tmp), new1)
  expect_equal(pred_before, pred_after)
})

test_that("bpm posterior object survives save/reload and predicts identically", {
  post        <- bpm_posterior(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("log_f", m = 2)))
  pred_before <- predict(post, new1)
  tmp <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(post, tmp)
  pred_after <- predict(readRDS(tmp), new1)
  expect_equal(pred_before, pred_after)
})

test_that("a bpm fitted inside a function does not capture that function's data", {
  wrap <- function(dd) bpm_fit(y ~ x1 + x2, data = dd, family = "binomial",
                              prior = bpm_prior("flat"))
  f <- wrap(toy)
  expect_identical(environment(bpm_posterior(f)$terms), globalenv())
  expect_identical(environment(f$formula), globalenv())
})

test_that("serialised bpm size does not grow with the development sample", {
  skip_if_not_installed("survival")
  # Unforced promises (the family-object leak) only survive in uncompiled code.
  old <- compiler::enableJIT(0)
  on.exit(compiler::enableJIT(old), add = TRUE)

  sim <- function(n) {
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
    d$time   <- rexp(n, 0.1 * exp(0.5 * d$x1))
    d$status <- rbinom(n, 1, 0.7)
    d$y      <- rbinom(n, 1, 0.3)
    d
  }
  size <- function(n, family) {
    d <- sim(n)
    p <- if (family == "binomial")
      bpm_posterior(bpm_fit(y ~ x1 + x2, data = d, family = family, prior = bpm_prior("flat")))
    else
      bpm_posterior(bpm_fit(survival::Surv(time, status) ~ x1 + x2, data = d,
                       family = family, prior = bpm_prior("flat")), time = 5)
    length(serialize(p, NULL))
  }
  for (fam in c("binomial", "cox", "weibull"))
    expect_lt(size(5000, fam) - size(200, fam), 1000, label = fam)
})

test_that("text predictors keep their categories", {
  d <- toy
  d$grp <- as.character(d$grp)
  ff <- bpm_fit(y ~ x1 + grp, data = toy, family = "binomial", prior = bpm_prior("flat"))
  fc <- bpm_fit(y ~ x1 + grp, data = d, family = "binomial", prior = bpm_prior("flat"))
  one <- data.frame(x1 = 0.3, grp = "B")
  expect_equal(coef(fc), coef(ff))
  expect_equal(predict(fc, one), predict(ff, one))
  expect_equal(predict(bpm_posterior(fc), one), predict(ff, one))
  expect_equal(predict(bpm_project(fc), one), predict(bpm_project(ff), one))
  two <- data.frame(x1 = 0.3, grp = c("B", "C"))
  expect_error(predict(fc, two), "new level")
  custom <- bpm_project(fc, formula = ~ grp, data = d)
  expect_error(predict(custom, two), "new level")
})
