# Residuals

Residuals

## Usage

``` r
# S3 method for class 'semiBRM'
residuals(object, type = c("response", "deviance", "pearson"), ...)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- type:

  `"response"` for \\y - \hat p\\, `"pearson"` for Pearson residuals, or
  `"deviance"` for binomial deviance residuals.

- ...:

  unused.

## Value

A numeric vector.
