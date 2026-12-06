# Tidy a semiBRM fit

Tidy a semiBRM fit

## Usage

``` r
# S3 method for class 'semiBRM'
tidy(
  x,
  conf.int = FALSE,
  conf.level = 0.95,
  type = c("asymptotic", "hessian", "sandwich"),
  ...
)

# S3 method for class 'semiBRM'
glance(x, ...)

# S3 method for class 'semiBRM'
augment(x, newdata = NULL, se_fit = FALSE, ...)
```

## Arguments

- x:

  a fitted `semiBRM` object.

- conf.int:

  if `TRUE`, add Wald confidence limits.

- conf.level:

  confidence level used when `conf.int = TRUE`.

- type:

  variance estimator. See
  [`vcov.semiBRM`](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md).

- ...:

  unused.

- newdata:

  optional data for `augment`.

- se_fit:

  if `TRUE`, add `.se.fit` to augmented data.

## Value

A data frame.

## Examples

``` r
set.seed(1)
n <- 60
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
d$y <- as.integer(d$x1 - 0.4 * d$x2 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 8))
if (requireNamespace("broom", quietly = TRUE)) {
  broom::tidy(fit, conf.int = TRUE)
  broom::glance(fit)
  head(broom::augment(fit))
}
#>           x1          x2   .fitted      .resid     .index y
#> 1 -0.6264538  2.40161776 0.1920773 -0.19207731 -1.6868401 0
#> 2  0.1836433 -0.03924000 0.4849997  0.51500029  0.2009690 1
#> 3 -0.8356286  0.68973936 0.2121324 -0.21213242 -1.1401692 0
#> 4  1.5952808  0.02800216 0.9146881  0.08531193  1.5829170 1
#> 5  0.3295078 -0.74327321 0.6709623  0.32903774  0.6576852 1
#> 6 -0.8204684  0.18879230 0.2297492 -0.22974918 -0.9038258 0
```
