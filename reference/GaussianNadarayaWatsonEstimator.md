# Nadaraya-Watson estimator with a Gaussian kernel

Estimates \\E\[y \mid x\]\\ with a Gaussian Nadaraya-Watson kernel. If
`args` is omitted, the leave-one-out estimator is returned.
Probabilities are `NA` when every kernel weight underflows, rather than
`NaN` from a `0/0` ratio.

## Usage

``` r
GaussianNadarayaWatsonEstimator(x, y, h, args = NULL)
```

## Arguments

- x:

  numeric vector or matrix of training covariates.

- y:

  numeric response of the same length as `nrow(x)`.

- h:

  positive bandwidth. A scalar is recycled across columns of a matrix
  `x`.

- args:

  optional evaluation points. A vector is used for univariate `x`; a
  matrix with the same number of columns as `x` is used otherwise.

## Value

Numeric vector of conditional-expectation estimates.

## Examples

``` r
n <- 40
x <- rnorm(n)
y <- x + rnorm(n)
h <- stats::sd(x) * n^(-1/5)
GaussianNadarayaWatsonEstimator(x, y, h, args = 0)
#> [1] 0.08556514
```
