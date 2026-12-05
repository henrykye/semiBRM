test_that("the fit recovers the sign of the index and a finite likelihood", {
  cf <- coef(.fit_test)
  expect_named(cf, c("x1", "x2"))
  expect_equal(unname(cf["x1"]), -1)
  expect_true(is.finite(cf["x2"]))
  expect_gt(unname(cf["x2"]), 0)
  expect_lt(abs(unname(cf["x2"]) - 0.5), 0.35)
  expect_true(is.finite(.fit_test$log.likelihood))
  expect_s3_class(.fit_test, "semiBRM")
  expect_equal(.fit_test$anchor, "x1")
  expect_equal(.fit_test$anchor.sign, -1)
  expect_length(.fit_test$fitted.values, .n_test)
  expect_true(all(is.finite(.fit_test$fitted.values)))
})

test_that("normalize and sign select the anchor", {
  set.seed(4)
  n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- as.integer(0.5 * d$x1 - d$x2 + rnorm(n) > 0)
  fit <- semiBRM(y ~ x1 + x2, data = d, normalize = "x2", sign = -1,
                 control = list(iterlim = 12))
  expect_equal(unname(coef(fit)["x2"]), -1)
  expect_equal(fit$anchor, "x2")
  expect_equal(fit$normalize, "x2")
})

test_that("a single regressor is fully normalized", {
  set.seed(5)
  n <- 40
  x1 <- rnorm(n)
  y <- as.integer(x1 + rnorm(n) > 0)
  fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
  expect_equal(unname(coef(fit)), 1)
  expect_equal(fit$rank, 0L)
  expect_true(is.finite(logLik(fit)))
})

test_that("a binary anchor is rejected", {
  set.seed(6)
  n <- 40
  d <- data.frame(
    y = rbinom(n, 1, 0.5),
    g = rbinom(n, 1, 0.5),
    x2 = rnorm(n)
  )
  expect_error(
    semiBRM(y ~ g, data = d),
    "continuous"
  )
})

test_that("factors, missing values, and subset follow the model frame", {
  set.seed(7)
  n <- 90
  d <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    g = factor(sample(c("a", "b"), n, replace = TRUE))
  )
  d$y <- factor(
    ifelse(-d$x1 + 0.4 * d$x2 + (d$g == "b") + rnorm(n) > 0, "yes", "no"),
    levels = c("no", "yes")
  )
  d$x1[c(1L, 2L, 10L)] <- NA
  fit <- semiBRM(
    y ~ x1 + g + x2, data = d,
    subset = seq_len(n) > 4,
    control = list(iterlim = 12)
  )
  expect_equal(nobs(fit), n - 5L)
  expect_true(all(fit$y %in% c(0, 1)))
  expect_gt(mean(fit$y), 0)
  expect_equal(fit$y.levels, c("no", "yes"))
  expect_false("(Intercept)" %in% names(coef(fit)))
  expect_true(any(grepl("^g", names(coef(fit)))))
  expect_s3_class(terms(fit), "terms")
  expect_equal(attr(terms(fit), "intercept"), 0L)
  expect_true("g" %in% names(fit$xlevels))
  expect_s3_class(na.action(fit), "omit")
  nd <- data.frame(x1 = 0, g = factor("b", levels = c("a", "b")), x2 = 0.2)
  pr <- predict(fit, newdata = nd)
  expect_length(pr, 1L)
  expect_true(is.finite(pr) || is.na(pr))
})
