<!-- README.md is generated from README.Rmd. Please edit that file -->

# semiBRM: Semiparametric Binary Response Models

**semiBRM** fits the Klein and Spady (1993) single-index binary response
model. The link is estimated by a leave-one-out Gaussian Nadaraya-Watson
kernel, and the slope ratios are estimated by quasi-maximum likelihood.
The formula interface follows `glm()`.

The intercept is not identified. One continuous regressor is normalized
to \(\pm 1\) (`normalize` chooses the column; `sign` chooses the sign,
or `"auto"` aligns it with a probit pilot). The remaining coefficients
are ratios to that anchor.

Computation is in C++ through [Rcpp](https://www.rcpp.org/), with
optional OpenMP. The thread count is set when the package loads and
respects `OMP_THREAD_LIMIT` and `_R_CHECK_LIMIT_CORES_`.

## Installation

The development version can be installed from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("henrykye/semiBRM")
```

## Example

``` r
library(semiBRM)
set.seed(1)
n <- 400
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
d$y <- as.integer(d$x1 - 0.5 * d$x2 + 0.25 * d$x3 + rnorm(n) > 0)

fit <- semiBRM(y ~ x1 + x2 + x3, data = d)
coef(fit)          # anchor is +/- 1; the rest are ratios
vcov(fit)          # Klein-Spady asymptotic variance
head(predict(fit)) # P(Y = 1 | x), a numeric vector
predict(fit, se.fit = TRUE)
MarginalEffects(fit, "x2", delta = 0.1, trimming = TRUE)
plot(fit)          # nonparametric link vs probit and logit
```

See `vignette("semiBRM")` for a comparison with `glm()`.

## References

Klein, R. W., & Spady, R. H. (1993). An efficient semiparametric
estimator for binary response models. *Econometrica*, *61*(2), 387-421.
<https://doi.org/10.2307/2951556>
