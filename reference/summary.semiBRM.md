# Summary of a semiBRM fit

Summary of a semiBRM fit

## Usage

``` r
# S3 method for class 'semiBRM'
summary(object, type = c("asymptotic", "hessian", "sandwich"), ...)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- type:

  variance estimator passed to
  [`vcov.semiBRM`](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md).
  Bootstrap variances are not used here; request those from `vcov`.

- ...:

  unused.

## Value

An object of class `summary.semiBRM`.
