# the mvnormal prior: full-covariance Gaussian prior on all coefficients (e.g. a hub's
# posterior predictive), fitted by penalised IRLS; bpm_likelihood() removes it.

mk_prior <- function(nm, mean = rep(0, length(nm)), sd = rep(1, length(nm)), rho = 0.3) {
  R <- matrix(rho, length(nm), length(nm)); diag(R) <- 1
  S <- diag(sd, length(nm)) %*% R %*% diag(sd, length(nm))
  dimnames(S) <- list(nm, nm)
  bpm_prior("mvnormal", setNames(mean, nm), S)
}
nm3 <- c("(Intercept)", "x1", "x2")

test_that("constructor validates its input", {
  S <- diag(2)
  expect_error(bpm_prior("mvnormal", c(0, 0), S), "unique names")
  expect_error(bpm_prior("mvnormal", c(a = 0, a = 0), S), "unique names")
  expect_error(bpm_prior("mvnormal", c(a = 0, b = NA), S), "finite")
  expect_error(bpm_prior("mvnormal", c(a = 0, b = 0), diag(3)), "2 x 2")
  expect_error(bpm_prior("mvnormal", c(a = 0, b = 0), matrix(c(1, 2, 2, 1), 2)), "positive definite")
  expect_error(bpm_prior("mvnormal", c(a = 0, b = 0), matrix(c(1, 0.5, 0.2, 1), 2)), "symmetric")
  expect_error(bpm_prior("mvnormal", c(a = 0, b = 0), matrix(c(1, 0, 0, 1), 2,
                                                  dimnames = list(c("b", "a"), c("b", "a")))),
               "must equal")
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = "mvnormal"),
               "mean and covariance")
  pr <- bpm_prior("mvnormal", c(a = 1, b = 2), diag(c(4, 9)))
  expect_s3_class(pr, c("prior_mvnormal", "bpm_prior"))
  expect_equal(unname(pr$precision), diag(c(1 / 4, 1 / 9)))
  expect_output(print(pr), "multivariate normal \\(2 coefficients\\)")
})

test_that("the fit is the MAP: it matches mgcv with the prior as a fixed penalty", {
  pr <- mk_prior(nm3, mean = c(-0.5, 0.3, -0.2), sd = c(0.5, 0.3, 0.3))
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = pr)
  expect_identical(f$fit_method, "irls_mvnormal")
  X   <- model.matrix(~ x1 + x2, toy)
  off <- as.vector(X %*% pr$mean[colnames(X)])
  g   <- mgcv::gam(toy$y ~ X - 1 + offset(off), family = binomial(),
                    paraPen = list(X = list(pr$precision[colnames(X), colnames(X)])),
                    sp = 1)
  expect_equal(unname(coef(f)), unname(pr$mean[colnames(X)] + coef(g)), tolerance = 1e-6)
  expect_equal(unname(vcov(f)), unname(g$Vp), tolerance = 1e-6)
})

test_that("the prior is matched by name, in any order; mismatches are errors", {
  pr  <- mk_prior(nm3, mean = c(-0.5, 0.3, -0.2))
  rev <- bpm_prior("mvnormal", pr$mean[3:1], pr$cov[3:1, 3:1])
  f1 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = pr)
  f2 <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = rev)
  expect_equal(coef(f1), coef(f2))
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = pr),
               "Not in the model: x2")
  expect_error(bpm_fit(y ~ x1 + x2 + grp, data = toy, family = "binomial", prior = pr),
               "Missing from the prior: grpB")
  prg <- mk_prior(c("(Intercept)", "x1", "grpB"))
  expect_no_error(bpm_fit(y ~ x1 + grp, data = toy, family = "binomial", prior = prg))
})

test_that("bpm_likelihood() removes the prior exactly", {
  pr <- mk_prior(nm3, mean = c(-0.5, 0.3, -0.2), sd = c(0.5, 0.3, 0.3))
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = pr)
  lk <- bpm_likelihood(f)
  P0 <- pr$precision[nm3, nm3]
  # curvature: posterior precision = likelihood precision + prior precision
  expect_equal(unname(lk$precision + P0), unname(solve(vcov(f))), tolerance = 1e-8)
  # score: at the mode the likelihood's score balances the prior's
  expect_equal(unname(lk$score), unname(as.vector(P0 %*% (coef(f) - pr$mean[nm3]))),
               tolerance = 1e-6)
  # recombining the summary with the prior returns the fit
  Vr <- solve(solve(lk$vcov) + P0)
  mr <- as.vector(Vr %*% (solve(lk$vcov, lk$coefficients) + P0 %*% pr$mean[nm3]))
  expect_equal(mr, unname(coef(f)), tolerance = 1e-6)
  expect_equal(unname(Vr), unname(vcov(f)), tolerance = 1e-8)
})

test_that("a vague prior gives the MLE; a tight prior gives the prior mean", {
  vague <- mk_prior(nm3, sd = rep(1e3, 3), rho = 0)
  f  <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = vague)
  ml <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = bpm_prior("flat"))
  expect_equal(coef(f), coef(ml), tolerance = 1e-4)
  tight <- mk_prior(nm3, mean = c(-1, 1, -1), sd = rep(1e-4, 3), rho = 0)
  ft <- bpm_fit(y ~ x1 + x2, data = toy, family = "binomial", prior = tight)
  expect_equal(unname(coef(ft)), c(-1, 1, -1), tolerance = 1e-4)
})

test_that("separation: the fit and its likelihood summary are finite", {
  set.seed(3); n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.15))
  d$y <- rbinom(n, 1, plogis(-1 + 0.5 * d$x1))
  d$y[d$x2 == 1] <- 0
  pr <- mk_prior(nm3, mean = c(-1, 0.4, 0), sd = c(0.5, 0.3, 0.5))
  f  <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = pr)
  expect_true(all(is.finite(coef(f))))
  lk <- bpm_likelihood(f)
  expect_true(all(is.finite(lk$coefficients)))
  expect_gt(min(eigen(lk$precision, only.values = TRUE)$values), 0)
})

test_that("a bpm can serve as the prior (e.g. the hub's predictive model)", {
  base <- bpm_fit(y ~ x1 + x2, data = toy[1:150, ], family = "binomial", prior = bpm_prior("ridge"))
  pr   <- bpm_prior("mvnormal", bpm_posterior(base))
  expect_equal(pr$mean, coef(base))
  f <- bpm_fit(y ~ x1 + x2, data = toy[151:300, ], family = "binomial", prior = pr)
  expect_true(all(is.finite(coef(f))))
  expect_error(bpm_prior("mvnormal", bpm_posterior(base), diag(3)), "not both")
})

test_that("survival fits still refuse it", {
  skip_if_not_installed("survival")
  set.seed(1)
  d <- data.frame(t = rexp(100), s = rbinom(100, 1, 0.7), x = rnorm(100))
  pr <- bpm_prior("mvnormal", c(x = 0), matrix(1, 1, 1))
  expect_error(bpm_fit(survival::Surv(t, s) ~ x, data = d, family = "cox", prior = pr),
               "support only")
})
