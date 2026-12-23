skip_if_not_installed("survival")
library(survival)

sim_ph <- function(n, rate = 0.05, cens = 0.03, beta = c(0.8, -0.5)) {
  X <- cbind(x1 = rnorm(n), x2 = rnorm(n))
  t_evt <- rexp(n, rate = rate * exp(as.numeric(X %*% beta)))
  t_cen <- rexp(n, rate = cens)
  data.frame(time = pmin(t_evt, t_cen), status = as.numeric(t_evt <= t_cen),
             x1 = X[, 1], x2 = X[, 2])
}

set.seed(101)
dcox <- sim_ph(600)
HORIZON  <- 10

test_that("bpm_fit dispatches on a Surv response", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  expect_s3_class(f, "bpm_fit")
  expect_null(f$posterior)
  expect_equal(f$fit_method, "coxph_breslow")
  expect_equal(names(coef(f)), c("x1", "x2"))
})

test_that("coefficients match survival::coxph", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  cx <- coxph(Surv(time, status) ~ x1 + x2, data = dcox, ties = "breslow")
  expect_equal(coef(f), coef(cx))
  expect_equal(vcov(f), vcov(cx), ignore_attr = TRUE)
})

test_that("time applies only to Cox fits", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  expect_error(predict(f, dcox), "horizon")

  g <- bpm_fit(y ~ x, data = data.frame(x = rnorm(50), y = rbinom(50, 1, .4)),
              family = "binomial", prior = bpm_prior("flat"))
  expect_error(bpm_posterior(g, time = 5), "only to survival fits")
  expect_error(bpm_likelihood(g, time = 5), "only to survival fits")
})

test_that("bpm_posterior() without time gives a coefficients-only bpm", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  m <- bpm_posterior(f)

  expect_s3_class(m, "bpm_lp")
  expect_s3_class(m, "bpm")                      # inherits every bpm method
  expect_null(m$family)
  expect_equal(m$scale, "coefficients")
  expect_equal(coef(m), coef(f))                 # no intercept
  expect_equal(m$vcov, vcov(f), ignore_attr = TRUE)
  expect_output(print(m), "coefficients only")
})

test_that("predict() on a horizon-free Cox bpm returns the linear predictor", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  m  <- bpm_posterior(f)
  nd <- data.frame(x1 = c(-1, 0.5, 1), x2 = c(0.5, -0.2, -0.5))
  lp <- as.numeric(as.matrix(nd) %*% coef(m))    # uncentred, no intercept

  expect_equal(predict(m, nd), lp)               # default type is "link"
  expect_equal(predict(m, nd, type = "link"), lp)
  expect_error(predict(m, nd, type = "response"), "no baseline hazard")

  se <- predict(m, nd, type = "link", se.fit = TRUE)
  expect_equal(se$fit, lp)
  expect_true(all(se$se.fit > 0))

  iv <- predict(m, nd, type = "link", interval = 0.95)
  expect_true(all(iv$lwr < iv$fit & iv$fit < iv$upr))

  # A horizon-bearing bpm still defaults to "response"
  expect_equal(predict(bpm_posterior(f, time = HORIZON), nd),
               predict(bpm_posterior(f, time = HORIZON), nd, type = "response"))
})

test_that("factor covariates keep the same contrasts with and without time", {
  # model.matrix() switches a factor to full dummy coding when the intercept is
  # dropped, so building the linear-predictor design from intercept-free terms
  # would yield one column too many. Columns must be selected by name instead.
  set.seed(909)
  d <- dcox
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE), levels = c("a","b","c"))
  f  <- bpm_fit(Surv(time, status) ~ x1 + g, data = d, family = "cox",
               prior = bpm_prior("flat"))

  full <- bpm_posterior(f, time = HORIZON)
  lp   <- bpm_posterior(f)
  expect_equal(names(coef(lp)), c("x1", "gb", "gc"))
  expect_equal(names(coef(full)), c("(Intercept)", "x1", "gb", "gc"))

  nd <- data.frame(x1 = c(-0.5, 0.5, 1), g = factor(c("a", "b", "c"),
                                                    levels = c("a","b","c")))
  expect_equal(predict(lp, nd),
               predict(full, nd, type = "link") - coef(full)[["(Intercept)"]])
  expect_no_error(predict(full, nd))

  # a level unseen at fit time is an error, not a silent recode
  bad <- data.frame(x1 = 0, g = factor("z", levels = "z"))
  expect_error(predict(lp, bad))
})

test_that("the linear predictor is degenerate at the covariate origin", {
  # With no intercept, x = 0 gives lp = 0 with zero variance for every beta.
  # The horizon-bearing object does not have this property: the baseline
  # hazard is exactly what remains uncertain there.
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  nd <- data.frame(x1 = 0, x2 = 0)

  lp <- predict(bpm_posterior(f), nd, type = "link", se.fit = TRUE)
  expect_equal(lp$fit, 0)
  expect_equal(lp$se.fit, 0)

  full <- predict(bpm_posterior(f, time = HORIZON), nd, type = "link", se.fit = TRUE)
  expect_gt(full$se.fit, 0)
})

test_that("bpm_likelihood() without time is a plain coefficients-only list", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  lk <- bpm_likelihood(f)
  expect_false(inherits(lk, "bpm"))
  expect_null(lk$family)
  expect_equal(lk$scale, "coefficients")
  expect_equal(lk$coefficients, coef(f))
})

test_that("bpm_check works on the coefficients-only scale", {
  set.seed(505)
  dev  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(1500), family = "cox", prior = bpm_prior("flat"))
  same <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(1200), family = "cox", prior = bpm_prior("flat"))
  att  <- bpm_fit(Surv(time, status) ~ x1 + x2,
                 data = sim_ph(1200, beta = c(0.4, -0.25)), family = "cox", prior = bpm_prior("flat"))

  ok <- bpm_check(bpm_posterior(dev), bpm_likelihood(same))
  expect_equal(ok$df, 2L)                        # no intercept -> p df, not p+1
  expect_equal(ok$components$component, c("Calibration slope", "Shape"))
  expect_equal(ok$scale, "coefficients")
  expect_output(print(ok), "Coefficients only")
  expect_gt(ok$p.value, 0.01)

  expect_lt(bpm_check(bpm_posterior(dev), bpm_likelihood(att))$p.value, 1e-6)
})

test_that("the coefficients-only test is the augmented one minus its first row", {
  set.seed(606)
  dev <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(1500), family = "cox", prior = bpm_prior("flat"))
  hot <- bpm_fit(Surv(time, status) ~ x1 + x2,
                data = sim_ph(1200, rate = 0.15), family = "cox", prior = bpm_prior("flat"))

  aug <- bpm_check(bpm_posterior(dev, time = HORIZON), bpm_likelihood(hot, time = HORIZON))
  cf  <- bpm_check(bpm_posterior(dev),            bpm_likelihood(hot))

  # Sigma_plus[-1, -1] is exactly V, and taking the intercept first in the
  # Sigma^-1 metric leaves the marginal quadratic form on the beta block.
  expect_equal(cf$components$statistic,
               aug$components$statistic[-1], tolerance = 1e-8)
  expect_equal(aug$statistic,
               aug$components$statistic[1] + cf$statistic, tolerance = 1e-8)
})

test_that("unsupported priors are refused for Cox", {
  expect_error(bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox,
                      family = "cox", prior = bpm_prior("log_f", m = 2)), "only .*flat")
})

test_that("bpm_posterior(time) returns a well-formed bpm", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  m <- bpm_posterior(f, time = HORIZON)

  expect_s3_class(m, "bpm")
  expect_equal(names(coef(m)), c("(Intercept)", "x1", "x2"))
  expect_equal(m$family$link, "cloglog")
  expect_equal(dim(m$vcov), c(3L, 3L))
  expect_equal(m$vcov, t(m$vcov))
  expect_gt(min(eigen(m$vcov, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_equal(unname(coef(m)[-1]), unname(coef(f)))
  expect_equal(m$vcov[-1, -1], vcov(f), ignore_attr = TRUE)
})

test_that("log H0(time) matches Breslow from survival::basehaz", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  cx <- coxph(Surv(time, status) ~ x1 + x2, data = dcox, ties = "breslow")
  bh <- basehaz(cx, centered = FALSE)
  ref <- max(bh$hazard[bh$time <= HORIZON])
  expect_equal(bpm_posterior(f, time = HORIZON)$H0, ref, tolerance = 1e-8)
})

test_that("the same fit packages at many horizons", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  h  <- vapply(c(5, 10, 20), function(t) bpm_posterior(f, time = t)$H0, 0)
  expect_true(all(diff(h) > 0))
  # slopes are horizon-free; only the intercept block moves
  b <- lapply(c(5, 10, 20), function(t) coef(bpm_posterior(f, time = t))[-1])
  expect_equal(b[[1]], b[[2]]); expect_equal(b[[2]], b[[3]])
})

test_that("bpm_likelihood() matches bpm_posterior() for a Cox fit but is a plain list", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  lk <- bpm_likelihood(f, time = HORIZON); po <- bpm_posterior(f, time = HORIZON)
  expect_equal(lk$coefficients, po$coefficients)
  expect_equal(lk$vcov, po$vcov)
  # Not a bpm: bpm_check() refuses a bpm as `local`, and for Cox the
  # unpenalised fit legitimately serves as both sides.
  expect_false(inherits(lk, "bpm"))
  expect_no_error(bpm_check(po, lk))
})

test_that("bpm_check runs end to end on Cox fits", {
  set.seed(404)
  dev  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(1500), family = "cox", prior = bpm_prior("flat"))
  same <- bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(1200), family = "cox", prior = bpm_prior("flat"))
  hot  <- bpm_fit(Surv(time, status) ~ x1 + x2,
                 data = sim_ph(1200, rate = 0.10), family = "cox", prior = bpm_prior("flat"))

  m <- bpm_posterior(dev, time = HORIZON)
  expect_gt(bpm_check(m, bpm_likelihood(same, time = HORIZON))$p.value, 0.01)

  ch <- bpm_check(m, bpm_likelihood(hot, time = HORIZON))
  expect_lt(ch$p.value, 1e-6)
  # A doubled baseline hazard is a pure log H0 shift, so it must land on the
  # first component, which for a Cox bpm is log H0(time).
  expect_lt(ch$components$p.value[1], 1e-6)
  expect_equal(ch$df, 3L)
})

test_that("time outside the observed range errors or warns", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  expect_error(bpm_posterior(f, time = 1e-6), "No events at or before")
  expect_warning(bpm_posterior(f, time = 1e6), "exceeds the largest observed time")
  expect_error(bpm_posterior(f, time = -1), "positive number")
})

test_that("prediction works through the cloglog link", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox", prior = bpm_prior("flat"))
  m  <- bpm_posterior(f, time = HORIZON)
  nd <- data.frame(x1 = c(-1, 0, 1), x2 = c(0.5, 0, -0.5))

  pe <- predict(m, nd, method = "pe")
  eta <- as.numeric(cbind(1, as.matrix(nd)) %*% coef(m))
  expect_equal(pe, 1 - exp(-exp(eta)))          # cloglog, not logistic
  expect_true(all(pe > 0 & pe < 1))

  pm <- predict(m, nd, method = "pm")
  expect_true(all(pm > 0 & pm < 1))
  expect_error(predict(m, nd, method = "pm_mackay"), "logit")

  # link scale and interval ordering
  expect_equal(predict(m, nd, type = "link"), eta)
  iv <- predict(m, nd, interval = 0.95)
  expect_true(all(iv$lwr < iv$upr))
})

test_that("Sigma_plus agrees with the sampling distribution", {
  skip_on_cran()
  # Reference is the Monte Carlo covariance of (log H0(time), beta_hat) over
  # independent datasets -- the quantity the asymptotic formula targets.
  #
  # NOT the nonparametric bootstrap: resampling subjects with replacement
  # duplicates event times, and the extra ties inflate the variability of the
  # Breslow estimator. That reference reports the baseline-hazard variance as
  # ~25% too small at n = 1200 when it is in fact correct to within 2% at
  # n = 5000. Checked at three sample sizes; the ratios converge to 1.
  set.seed(303)
  R <- 500; N <- 2000
  out <- lapply(seq_len(R), function(i) {
    f <- tryCatch(bpm_fit(Surv(time, status) ~ x1 + x2, data = sim_ph(N),
                         family = "cox", prior = bpm_prior("flat")), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    m <- tryCatch(suppressWarnings(bpm_posterior(f, time = HORIZON)),
                  error = function(e) NULL)
    if (is.null(m)) NULL else list(b = coef(m), V = m$vcov)
  })
  out <- Filter(Negate(is.null), out)
  expect_gt(length(out), 0.9 * R)

  mc  <- stats::cov(t(vapply(out, `[[`, numeric(3), "b")))
  ana <- Reduce(`+`, lapply(out, `[[`, "V")) / length(out)
  msg <- paste(utils::capture.output(print(round(ana / mc, 3))), collapse = "\n")

  # Variances, including the baseline-hazard entry that the derivation adds.
  expect_true(all(abs(diag(ana) / diag(mc) - 1) < 0.2), info = msg)

  # The cross terms carry the sign convention of -d'V/H0; a sign slip would
  # leave the matrix symmetric and positive-definite but corrupt every
  # correlation, so check those directly rather than via ratios.
  expect_lt(max(abs(cov2cor(ana)[1, -1] - cov2cor(mc)[1, -1])), 0.1)
  expect_equal(sign(cov2cor(ana)[1, -1]), sign(cov2cor(mc)[1, -1]))
})

# ---- model = FALSE: horizons fixed at fit time --------------------------------

test_that("model = FALSE requires time for a Cox fit", {
  expect_error(
    bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox",
           prior = bpm_prior("flat"), model = FALSE),
    "needs `time`")
})

test_that("model = FALSE keeps no individual-level data, only stored horizons", {
  f0 <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox",
               prior = bpm_prior("flat"), model = FALSE, time = c(5, HORIZON))
  f1 <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox",
               prior = bpm_prior("flat"))

  expect_null(f0$model)
  expect_null(f0$cox$X)
  expect_null(f0$cox$time)
  expect_null(f0$cox$status)

  expect_equal(bpm_posterior(f0, time = HORIZON), bpm_posterior(f1, time = HORIZON))
  expect_equal(bpm_posterior(f0, time = 5), bpm_posterior(f1, time = 5))
  expect_equal(bpm_posterior(f0), bpm_posterior(f1))      # horizon-free still available
  expect_error(bpm_posterior(f0, time = 7), "stored only at time")
  expect_output(print(f0), "horizons available")
  expect_output(print(f0), sprintf("n = %d", nrow(dcox)))
})

test_that("time given at fit time is validated", {
  expect_error(bpm_fit(Surv(time, status) ~ x1, data = dcox, family = "cox",
                      prior = bpm_prior("flat"), time = c(5, 5)), "duplicated")
  expect_error(bpm_fit(Surv(time, status) ~ x1, data = dcox, family = "cox",
                      prior = bpm_prior("flat"), time = -1), "positive")
  expect_error(bpm_fit(y ~ x1, data = toy, family = "binomial", prior = bpm_prior("flat"),
                      time = 5), "only to survival fits")
})

test_that("the packaged bpm does not capture the fitting environment", {
  f <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox",
              prior = bpm_prior("flat"))
  expect_identical(environment(bpm_posterior(f, time = HORIZON)$terms), globalenv())
  expect_identical(environment(bpm_posterior(f)$terms), globalenv())
  expect_identical(environment(f$formula), globalenv())
})

test_that("spline terms keep their training knots at prediction time", {
  skip_if_not_installed("splines")
  f  <- bpm_fit(Surv(time, status) ~ splines::ns(x1, 3) + x2, data = dcox,
               family = "cox", prior = bpm_prior("flat"))
  cx <- coxph(Surv(time, status) ~ splines::ns(x1, 3) + x2, data = dcox,
              ties = "breslow")
  nd <- data.frame(x1 = c(-1, 0, 1.5), x2 = c(0, 0.2, -0.4))
  expect_equal(predict(bpm_posterior(f), nd),
               unname(predict(cx, nd, type = "lp", reference = "zero")))
})

test_that("Sigma_plus matches survfit's Tsiatis standard error", {
  f  <- bpm_fit(Surv(time, status) ~ x1 + x2, data = dcox, family = "cox",
               prior = bpm_prior("flat"))
  cx <- coxph(Surv(time, status) ~ x1 + x2, data = dcox, ties = "breslow")
  nd <- data.frame(x1 = c(-1, 0, 1.5), x2 = c(0.5, 0, -0.4))

  # Ours: eta = log H0(t) + x'beta, and its SE.
  p       <- bpm_posterior(f, time = HORIZON)
  eta     <- predict(p, nd, type = "link")
  se_ours <- predict(p, nd, type = "link", se.fit = TRUE)$se.fit

  # survival's: cumulative hazard at t and its SE (std.chaz; note that
  # summary.survfit's std.err is the SE of S(t), not of the cumulative hazard).
  sf <- summary(survfit(cx, newdata = nd, ctype = 1), times = HORIZON)
  chaz <- as.numeric(sf$cumhaz)

  expect_equal(exp(eta), chaz, tolerance = 1e-8)
  expect_equal(se_ours, as.numeric(sf$std.chaz) / chaz, tolerance = 1e-6)
})

test_that("the baseline hazard follows the method for ties", {
  z <- transform(dcox, time = ceiling(time / 2) * 2); nd <- z[1:4, ]
  for (ti in c("breslow", "efron")) {
    cx <- survival::coxph(Surv(time, status) ~ x1 + x2, z, ties = ti, model = TRUE)
    s  <- summary(survival::survfit(cx, nd, ctype = if (ti == "efron") 2 else 1), times = HORIZON)
    f  <- bpm_fit(Surv(time, status) ~ x1 + x2, z, family = "cox", prior = "flat", ties = ti)
    u  <- predict(bpm_posterior(f, time = HORIZON), nd, type = "link", se.fit = TRUE)
    expect_equal(exp(u$fit), as.numeric(s$cumhaz))
    expect_equal(u$se.fit, as.numeric(s$std.chaz / s$cumhaz))
  }
})
