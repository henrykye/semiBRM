test_that("Klein-Spady vcov is symmetric with a zero anchor", {
  V <- vcov(.fit_test)
  expect_equal(dimnames(V), list(names(coef(.fit_test)), names(coef(.fit_test))))
  expect_equal(V, t(V))
  expect_equal(unname(V[1, ]), c(0, 0))
  expect_equal(unname(V[, 1]), c(0, 0))
  expect_gt(V["x2", "x2"], 0)
  for (type in c("hessian", "sandwich")) {
    Vt <- vcov(.fit_test, type = type)
    expect_equal(Vt, t(Vt))
    expect_true(all(is.finite(Vt)))
    expect_equal(unname(Vt[1, 1]), 0)
  }
})

test_that("predict follows the glm return shape", {
  pr <- predict(.fit_test)
  expect_type(pr, "double")
  expect_length(pr, .n_test)
  expect_true(all(pr >= 0 & pr <= 1))
  link <- predict(.fit_test, type = "link")
  expect_equal(link, as.vector(.fit_test$x %*% coef(.fit_test)))
  se <- predict(.fit_test, se.fit = TRUE)
  expect_named(se, c("fit", "se.fit", "in.support"))
  expect_true(all(is.finite(se$se.fit)))
  expect_type(se$in.support, "logical")
  expect_warning(
    predict(.fit_test, boot.se = TRUE),
    "boot.se"
  )
  nd <- .d_test[1:3, ]
  expect_length(predict(.fit_test, newdata = nd, type = "response"), 3L)
})

test_that("marginal effects trim at trimming.level, not at r", {
  broken <- .fit_test
  broken$r <- 2
  me <- MarginalEffects(.fit_test, "x2", delta = 0.1, trimming = TRUE)
  me_r <- MarginalEffects(broken, "x2", delta = 0.1, trimming = TRUE)
  expect_named(me, c("Marg.Eff", "Std.Err"))
  expect_equal(me, me_r)
  expect_true(is.finite(me["Marg.Eff"]))
  expect_true(is.finite(me["Std.Err"]))
  expect_gt(unname(me["Std.Err"]), 0)
  qme <- MarginalEffects(.fit_test, variable = 1, delta = 0.1, p.cutoffs = c(0.25, 0.75))
  expect_equal(dim(qme), c(3L, 2L))
  expect_equal(colnames(qme), c("Marg.Eff", "Std.Err"))
})

test_that("bandwidth search accepts a custom grid and a one-class table", {
  grid <- BandwidthGridSearch(.fit_test, criterion = "accuracy", bandwidth = c(1e3, 2e3))
  expect_equal(nrow(grid$bandwidth), 2L)
  expect_equal(as.numeric(grid$bandwidth[, "bandwidth"]), c(1e3, 2e3))
  expect_true(is.finite(grid$criterion.value))
  expect_gte(grid$criterion.value, 0)
  expect_lte(grid$criterion.value, 1)
  prec <- BandwidthGridSearch(.fit_test, criterion = "precision", bandwidth = 1e3)
  expect_true(is.finite(prec$criterion.value) || is.na(prec$criterion.value))
  r2 <- BandwidthGridSearch(.fit_test, criterion = "McF.R2", bandwidth = c(0.4, 0.8))
  expect_equal(nrow(r2$bandwidth), 2L)
  expect_true(is.finite(r2$criterion.value))
})

test_that("a short bootstrap covariance has the right shape", {
  set.seed(9)
  n <- 50
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- as.integer(d$x1 - 0.3 * d$x2 + rnorm(n) > 0)
  fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 6))
  V <- vcov(fit, type = "bootstrap", nboot = 3L)
  expect_equal(dim(V), c(2L, 2L))
  expect_equal(unname(V[1, ]), c(0, 0))
  expect_true(is.finite(V[2, 2]))
})
