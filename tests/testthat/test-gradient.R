test_that("the analytical score matches a central finite difference", {
  set.seed(11)
  n <- 50
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  y <- as.numeric(-x1 + 0.4 * x2 + stats::rnorm(n) > 0)
  theta <- 0.25
  Z <- matrix(x2, ncol = 1)
  trim <- rep(1, n)
  ll_at <- function(th) {
    v <- -x1 + x2 * th
    h <- 1.06 * stats::sd(v) * n^(-1 / 6.01)
    semiBRM:::.ks_loglik_grad(y, v, Z, h, trim, 1L)$loglik
  }
  v0 <- -x1 + x2 * theta
  h0 <- 1.06 * stats::sd(v0) * n^(-1 / 6.01)
  g <- semiBRM:::.ks_loglik_grad(y, v0, Z, h0, trim, 1L)$gradient
  eps <- 1e-6
  fd <- (ll_at(theta + eps) - ll_at(theta - eps)) / (2 * eps)
  expect_equal(as.numeric(g), fd, tolerance = 1e-4)
  expect_true(is.finite(ll_at(theta)))
})

test_that("kernel estimates are finite or NA, never NaN, and thread-stable", {
  set.seed(3)
  n <- 40
  x <- stats::rnorm(n)
  y <- as.numeric(x + stats::rnorm(n) > 0)
  h <- stats::sd(x) * n^(-1 / 5)
  old <- get_num_threads()
  on.exit(set_num_threads(old), add = TRUE)
  set_num_threads(1L)
  a <- GaussianNadarayaWatsonEstimator(x, y, h)
  extreme <- GaussianNadarayaWatsonEstimator(x, y, h, args = c(-1e6, 0, 1e6))
  set_num_threads(2L)
  b <- GaussianNadarayaWatsonEstimator(x, y, h)
  expect_equal(a, b)
  expect_true(all(is.finite(a) | is.na(a)))
  expect_false(any(is.nan(a)))
  expect_false(any(is.nan(extreme)))
  expect_true(all(extreme >= 0 | is.na(extreme)))
  expect_true(all(extreme <= 1 | is.na(extreme)))
})
