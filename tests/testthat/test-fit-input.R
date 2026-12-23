test_that("the ridge prior is right without an intercept", {
  set.seed(8)
  d <- data.frame(x1 = rnorm(300), x2 = rnorm(300, 5, 3), g = factor(rep(c("a", "b", "c"), 100)))
  d$y <- rbinom(300, 1, plogis(0.5 * d$x1 - 0.1 * d$x2))
  for (fm in list(y ~ x1 + x2 - 1, y ~ x1 + g - 1, y ~ x1 + x2)) {
    f  <- bpm_fit(fm, data = d, family = "binomial", prior = "ridge")
    pf <- f$prior_fitted
    X  <- model.matrix(fm, d)
    expect_named(coef(f), colnames(X))
    expect_named(pf$precision, colnames(X))
    # the mode under the prior that it says it used
    P <- diag(pf$precision, nrow = ncol(X)); b <- rep(0, ncol(X))
    for (k in 1:50) {
      mu <- plogis(drop(X %*% b))
      b  <- b + solve(crossprod(X, mu * (1 - mu) * X) + P, crossprod(X, d$y - mu) - P %*% b)
    }
    expect_equal(unname(coef(f)), as.vector(b), tolerance = 1e-6)
    expect_equal(predict(f, d, method = "pe"), plogis(drop(X %*% b)), tolerance = 1e-6,
                 ignore_attr = TRUE)
  }
  expect_error(bpm_fit(y ~ x2 - 1, data = d, family = "binomial"), "needs an intercept")
  # little to shrink: close to glm
  f <- bpm_fit(y ~ x1 + x2 - 1, data = d, family = "binomial")
  expect_equal(coef(f), coef(glm(y ~ x1 + x2 - 1, binomial, d)), tolerance = 0.2)
})

test_that("what cannot be used is an error, not ignored", {
  d <- transform(toy, o = 1, x3 = 2 * x1)
  expect_error(bpm_fit(y ~ x1 + offset(o), data = d, family = "binomial"), "offset")
  expect_error(bpm_fit(y ~ x1, data = d, family = "binomial", weights = rep(1, n_toy)),
               "Unused argument.*weights")
  expect_error(bpm_fit(y ~ x1, data = d, family = "binomial", pior = "flat"), "pior")
  expect_error(bpm_fit(y ~ x1, data = d, family = "binomial", prior = "log_f", m = 5),
               "settings of a prior")
  for (p in c("flat", "jeffreys"))
    expect_error(bpm_fit(y ~ x1 + x3, data = d, family = "binomial", prior = p),
                 "collinear: x3")
  expect_no_error(bpm_fit(y ~ x1 + x3, data = d, family = "binomial", prior = "ridge"))
  skip_if_not_installed("survival")
  s <- data.frame(t = rexp(80), e = 1, x = rnorm(80), o = 1)
  for (k in c("cox", "weibull"))
    expect_error(bpm_fit(survival::Surv(t, e) ~ x + offset(o), data = s, family = k,
                         prior = "flat"), "offset")
})

test_that("messages name what the user knows", {
  f <- bpm_fit(y ~ x1, data = toy, family = "binomial", prior = "ridge")
  expect_error(bpm_likelihood(bpm_posterior(f), prior = "ridge"), "\"ridge\" prior cannot")
  expect_error(predict(f, toy, method = "pm_proj"), "bpm_project\\(fit\\)")
  expect_equal(bpm_prior(" ridge "), bpm_prior("ridge"))
  expect_equal(bpm_prior("log_f(+2)"), bpm_prior("log_f"))
  expect_error(bpm_prior("log_f(type = 2)"), "takes only `m`")
  V <- matrix(c(1e-8, 0, 8e-9, 1e-8), 2)
  expect_error(bpm_prior("mvnormal", c(a = 0, b = 0), V), "symmetric")
})

test_that("a number that becomes a category in new data is an error", {
  d <- transform(toy, s = rep(1:2, length.out = n_toy))
  f <- bpm_fit(y ~ x1 + s, data = d, family = "binomial")
  p <- predict(f, d[1:4, ])
  for (g in list(factor, as.character)) {
    n <- transform(d[1:4, ], s = g(s))
    for (m in list(f, bpm_posterior(f), bpm_project(f, compute_divergence = FALSE)))
      expect_error(predict(m, n), "`s` was a number")
  }
  expect_equal(predict(f, transform(d[1:4, ], s = as.integer(s))), p)
  expect_equal(predict(bpm_posterior(f), d[1:4, ]), p)
  # a term that is a number, made from a category, is fine
  h <- bpm_fit(y ~ x1 + I(as.numeric(as.character(s)) > 1), data = d, family = "binomial")
  expect_equal(predict(h, transform(d[1:4, ], s = factor(s))), predict(h, d[1:4, ]))
})

test_that("long terms and factor outcomes give no trouble", {
  d <- transform(toy, o = factor(y, labels = c("no", "yes")))
  fm <- o ~ x1 + factor(grp, levels = c("A", "B"),
                        labels = c("A rather long name for A", "A rather long name for B"))
  f <- bpm_fit(fm, data = d, family = "binomial")
  g <- bpm_fit(y ~ x1 + grp, data = d, family = "binomial")
  expect_equal(unname(coef(f)), unname(coef(g)))
  expect_no_warning(p <- predict(f, d[1:5, ]))
  expect_equal(p, predict(g, d[1:5, ]))
  expect_no_warning(predict(bpm_posterior(f), data.frame(x1 = 0, grp = "B")))
})

test_that("a category that nobody has is named", {
  d <- transform(toy, grp = factor(grp, levels = c("A", "B", "C")))
  expect_error(bpm_fit(y ~ grp, data = d, family = "binomial"), "grpC.*log_f")
  expect_error(bpm_fit(y ~ grp, data = d, family = "binomial", prior = "flat"), "grpC.*log_f")
  expect_no_error(bpm_fit(y ~ grp, data = d, family = "binomial", prior = "log_f"))
})
