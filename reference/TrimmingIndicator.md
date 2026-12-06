# Trimming indicator

Interior points of `x` receive 1 and boundary points receive 0. A point
is interior when it lies strictly between the `f` and `1 - f` sample
quantiles. For a matrix, a row is interior only if every column is
interior.

## Usage

``` r
TrimmingIndicator(x, f)
```

## Arguments

- x:

  a numeric vector or matrix.

- f:

  trimming level in \\(0, 0.5)\\.

## Value

An integer vector of ones and zeros with one entry per row of `x`.

## Examples

``` r
TrimmingIndicator(rnorm(30), 0.1)
#>  [1] 1 1 1 1 1 0 1 1 1 1 0 1 1 1 1 0 1 0 1 1 1 0 1 1 1 1 1 1 0 1
```
