# One modest fit shared by the test files. n and iterlim stay small so
# R CMD check finishes quickly while still exercising the estimator.
set.seed(20251205)
.n_test <- 140L
.x1 <- stats::rnorm(.n_test)
.x2 <- stats::rnorm(.n_test)
.y <- as.integer(-1.2 * .x1 + 0.6 * .x2 + stats::rnorm(.n_test) > 0)
.d_test <- data.frame(y = .y, x1 = .x1, x2 = .x2)
.fit_test <- semiBRM(
  y ~ x1 + x2,
  data = .d_test,
  control = list(iterlim = 25)
)
