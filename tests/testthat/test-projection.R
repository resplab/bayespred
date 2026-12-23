test_that("bpm_project() returns a bpm_proj_pm object for type='pm'", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  proj <- bpm_project(fit)
  expect_s3_class(proj, "bpm_proj_pm")
})

test_that("bpm_project() self-projection has correct coefficient names", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  proj <- bpm_project(fit)
  expect_named(coef(proj), c("(Intercept)", "x1", "x2"))
})

test_that("bpm_project() coefficients close to main coefs with large n, flat prior", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  proj <- bpm_project(fit)
  expect_equal(coef(proj), coef(fit), tolerance = 0.15)
})

test_that("bpm_project() requires data when model = FALSE", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"), model = FALSE)
  expect_error(bpm_project(fit), "Supply `data`|model = TRUE")
  proj <- bpm_project(fit, data = toy)
  expect_s3_class(proj, "bpm_proj_pm")
})

test_that("bpm_project(type='full') errors with not-yet-implemented message", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  expect_error(bpm_project(fit, type = "full"), "not yet implemented")
})

test_that("predict on bpm_project result (type='response') returns values in (0, 1)", {
  proj <- bpm_project(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat")))
  p    <- predict(proj, new1)
  expect_true(p > 0 && p < 1)
})

test_that("predict on bpm_project result (type='link') returns a finite numeric", {
  proj <- bpm_project(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat")))
  eta  <- predict(proj, new1, type = "link")
  expect_true(is.numeric(eta) && is.finite(eta))
})

test_that("predict on bpm_project result is close to predict(fit, method='pm') with large n", {
  fit    <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  proj   <- bpm_project(fit)
  p_pm   <- predict(fit, new1, method = "pm")
  p_proj <- predict(proj, new1)
  expect_equal(p_proj, p_pm, tolerance = 0.03)
})

test_that("predict on bpm_project result handles multiple rows", {
  proj  <- bpm_project(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat")))
  newdf <- data.frame(x1 = c(-1, 0, 1), x2 = c(0, 0, 0))
  p     <- predict(proj, newdf)
  expect_length(p, 3L)
  expect_true(all(p > 0 & p < 1))
})

test_that("custom projection onto fewer predictors works", {
  fit  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  proj <- bpm_project(fit, formula = ~ x1, data = toy)
  expect_s3_class(proj, "bpm_proj_pm")
  expect_named(coef(proj), c("(Intercept)", "x1"))
  p <- predict(proj, new1)
  expect_true(p > 0 && p < 1)
})

test_that("print on bpm_project result runs without error", {
  proj <- bpm_project(bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat")))
  expect_output(print(proj), "PM-Projected")
})

test_that("a projection onto a spline does not depend on who else is scored", {
  fit <- bpm_fit(y ~ splines::ns(x1, 3) + x2, data = toy, family = "binomial")
  for (f in list(~ splines::ns(x1, 3), ~ poly(x1, 2), ~ scale(x1) + x2)) {
    p <- bpm_project(fit, formula = f, data = toy)
    expect_equal(predict(p, toy[1:5, ]), predict(p, toy)[1:5])
  }
  # and it is the curve that was fitted
  p <- bpm_project(fit, formula = ~ splines::ns(x1, 3), data = toy)
  q <- suppressWarnings(glm(predict(fit, toy) ~ splines::ns(x1, 3), data = toy, family = binomial()))
  expect_equal(predict(p, toy[1:5, ]), unname(predict(q, toy[1:5, ], type = "response")), tolerance = 1e-6)
})

test_that("types pm and pe copy the posterior mean and the point estimate", {
  fit <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = "ridge")
  Z   <- cbind(`(Intercept)` = 1, x1 = toy$x1)
  f   <- function(p) suppressWarnings(glm.fit(Z, p, family = binomial())$coefficients)
  expect_equal(coef(bpm_project(fit, ~ x1, data = toy)), f(predict(fit, toy)))
  expect_equal(coef(bpm_project(fit, ~ x1, type = "pe", data = toy)),
               f(predict(fit, toy, method = "pe")))
  expect_equal(coef(bpm_project(fit, type = "pe")), coef(fit), tolerance = 1e-6)
  expect_output(print(bpm_project(fit, type = "pe")), "^PE-Projected")
  expect_error(bpm_project(fit, tpye = "pe"), "Unused argument")
})
