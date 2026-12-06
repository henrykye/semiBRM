# Fitted probabilities

Leave-one-out Nadaraya-Watson estimates of \\P(Y=1 \mid x)\\ on the
estimation sample. The default bandwidth is the Silverman rule of thumb
with exponent \\1/5\\.

## Usage

``` r
# S3 method for class 'semiBRM'
fitted(object, h = NULL, ...)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- h:

  optional positive bandwidth.

- ...:

  unused.

## Value

A numeric vector. With `na.exclude`, omitted rows are restored.
