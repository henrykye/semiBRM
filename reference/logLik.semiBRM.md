# Log-likelihood

The value is the trimmed quasi-log-likelihood at the estimate. `df`
counts free slope ratios only. The anchor coefficient is not counted
because it is normalized, and the nonparametric link is profiled out.

## Usage

``` r
# S3 method for class 'semiBRM'
logLik(object, ...)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- ...:

  unused.

## Value

An object of class `logLik`.
