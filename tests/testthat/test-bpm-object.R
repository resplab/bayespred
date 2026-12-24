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

test_that("published coefficients are matched to the predictors by name", {
  set.seed(3)
  d <- data.frame(x1 = rnorm(20), x2 = rnorm(20), sex = factor(rep(c("male", "female"), 10),
                                                               levels = c("male", "female")))
  b <- c("(Intercept)" = -1, x1 = 1, x2 = 0.5)
  V <- crossprod(matrix(c(3, 1, 0, 0, 2, 1, 1, 0, 1), 3)) / 100
  o <- c(3, 1, 2)
  m <- bpm(b, V, formula = ~ x1 + x2)
  s <- bpm(b[o], V[o, o], formula = ~ x1 + x2)
  expect_equal(predict(s, d, method = "pe"), predict(m, d, method = "pe"))
  expect_equal(predict(s, d, interval = 0.9), predict(m, d, interval = 0.9))
  expect_equal(predict(s, d, type = "link", se.fit = TRUE), predict(m, d, type = "link", se.fit = TRUE))
  expect_equal(unname(predict(s, d, method = "pe")), plogis(-1 + d$x1 + 0.5 * d$x2))
  # a coefficient for another category than the one in the design matrix
  k <- c("(Intercept)" = -1, sexmale = 1)
  expect_error(predict(bpm(k, diag(0.01, 2), formula = ~ sex), d),
               "No predictor for: sexmale. No coefficient for: sexfemale")
  g <- bpm(k, diag(0.01, 2), formula = ~ sex, xlevels = list(sex = c("female", "male")))
  expect_equal(unname(predict(g, d, method = "pe"))[1:2], plogis(c(0, -1)))
})

test_that("0/1 and FALSE/TRUE mean the same in new data", {
  set.seed(4)
  d <- data.frame(x = rnorm(200), ob = rep(c(TRUE, FALSE), 100))
  d$y <- rbinom(200, 1, plogis(d$x + d$ob))
  n <- transform(d, ob = as.numeric(ob))
  a <- bpm_fit(y ~ x + ob, d, "binomial", prior = "flat")
  b <- bpm_fit(y ~ x + ob, n, "binomial", prior = "flat")
  p <- unname(predict(a, d))
  expect_equal(unname(predict(a, n)), p)
  expect_equal(unname(predict(b, d)), p)
  expect_error(predict(a, transform(n, ob = 2)), "`ob` was TRUE/FALSE")
})

test_that("splines and the like need their constants", {
  set.seed(5)
  d <- data.frame(x = rnorm(300))
  d$y <- rbinom(300, 1, plogis(d$x))
  post <- bpm_posterior(bpm_fit(y ~ splines::ns(x, 3), d, "binomial"))
  b <- coef(post)
  V <- vcov(post)
  for (f in list(~ splines::ns(x, 3), ~ poly(x, 3), ~ scale(x), ~ log(splines::bs(x, knots = 0))))
    expect_error(bpm(b, V, formula = f), "depends on the data")
  n <- d[1:3, , drop = FALSE]
  expect_equal(predict(bpm(b, V, formula = post$terms), n), predict(post, n))
  s <- splines::ns(d$x, 3)
  fixed <- eval(substitute(~ splines::ns(x, knots = K, Boundary.knots = B),
                           list(K = unname(attr(s, "knots")), B = attr(s, "Boundary.knots"))))
  names(b)[-1] <- paste0(attr(terms(fixed), "term.labels"), 1:3)
  expect_equal(predict(bpm(b, unname(V), formula = fixed), n), predict(post, n))
  expect_s3_class(bpm(c("(Intercept)" = 0, "scale(x, 1, 2)" = 1), diag(2), formula = ~ scale(x, 1, 2)), "bpm")
})
