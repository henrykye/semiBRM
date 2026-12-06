# Confidence intervals

Wald intervals from
[`vcov.semiBRM`](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md).
The normalized coefficient is not estimated, so its interval is `NA`.

## Usage

``` r
# S3 method for class 'semiBRM'
confint(
  object,
  parm,
  level = 0.95,
  type = c("asymptotic", "hessian", "sandwich"),
  ...
)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- parm:

  optional coefficient names or positions.

- level:

  confidence level.

- type:

  variance estimator. See
  [`vcov.semiBRM`](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md).

- ...:

  unused.

## Value

A numeric matrix with columns for the lower and upper bounds.
