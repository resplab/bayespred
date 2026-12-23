b <- c("(Intercept)" = -1.2, x1 = 0.8, x2 = -0.5)
V <- diag(c(0.010, 0.004, 0.006))
dimnames(V) <- list(names(b), names(b))

test_that("bpm() builds a usable bpm object", {
  m <- bpm(b, V, formula = ~ x1 + x2)
  expect_s3_class(m, "bpm")
  expect_equal(coef(m), b)
  expect_equal(unname(vcov(m)), unname(V))
  expect_equal(m$family$link, "logit")
})

test_that("bpm() output predicts like a bpm_fit posterior", {
  set.seed(4)
  d <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
  d$y <- rbinom(200, 1, plogis(-1 + 0.8 * d$x1 - 0.5 * d$x2))
  fit  <- bpm_fit(y ~ x1 + x2, data = d, family = "binomial", prior = bpm_prior("flat"))
  post <- bpm_posterior(fit)

  rebuilt <- bpm(coef(post), post$vcov, formula = ~ x1 + x2)
  nd <- data.frame(x1 = c(-1, 0, 1), x2 = c(0.5, 0, -0.5))
  expect_equal(predict(rebuilt, nd), predict(post, nd))
})

test_that("bpm() works without a formula but cannot predict", {
  m <- bpm(b, V)
  expect_s3_class(m, "bpm")
  expect_null(m$terms)
  expect_error(predict(m, data.frame(x1 = 0, x2 = 0)))
})

test_that("bpm() validates its inputs", {
  expect_error(bpm(unname(b), V),            "named numeric vector")
  expect_error(bpm(b, V[1:2, 1:2]),          "square numeric matrix")
  expect_error(bpm(b, diag(c(0.01, -0.004, 0.006))), "positive semi-definite")
  expect_error(bpm(c(b, x1 = 1), cbind(rbind(V, 0), 0)), "duplicated names")
  expect_error(bpm(b, V, family = poisson()), "binomial")

  asym <- V; asym[1, 2] <- 0.5
  expect_error(bpm(b, asym), "symmetric")

  bad <- V; dimnames(bad) <- list(c("a", "b", "c"), c("a", "b", "c"))
  expect_error(bpm(b, bad), "Dimnames")
})

test_that("bpm() accepts a positive semi-definite (singular) vcov", {
  Vs <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 1), 3, 3)
  dimnames(Vs) <- list(names(b), names(b))
  expect_no_error(bpm(b, Vs))
})
