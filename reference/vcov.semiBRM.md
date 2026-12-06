# Variance-covariance matrix

Variance-covariance matrix

## Usage

``` r
# S3 method for class 'semiBRM'
vcov(
  object,
  type = c("asymptotic", "hessian", "sandwich", "bootstrap"),
  nboot = 50L,
  ...
)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- type:

  `"asymptotic"` is the Klein-Spady conditional-centered information
  matrix. `"hessian"` is the inverse observed Hessian of the trimmed
  quasi-log-likelihood. `"sandwich"` is the Hessian outer-product
  sandwich of that quasi-likelihood. `"bootstrap"` refits the model on
  resampled rows. The anchor row and column are zero because that
  coefficient is normalized.

- nboot:

  number of bootstrap replications when `type = "bootstrap"`.

- ...:

  unused.

## Value

A square matrix aligned with `coef(object)`.

## Examples

``` r
set.seed(1)
n <- 70
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- as.integer(x1 - 0.4 * x2 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1 + x2, control = list(iterlim = 12))
vcov(fit)[2, 2]
#> [1] 0.06660844
```
