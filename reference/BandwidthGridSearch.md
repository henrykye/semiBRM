# Bandwidth grid search

Scores a grid of bandwidths by in-sample leave-one-out fit on the
trimmed sample. The default grid is `n.bandwidth` log-spaced points on
\\\[h_0/3, 3 h_0\]\\, where \\h_0\\ is the Silverman \\n^{-1/5}\\
bandwidth. Pass `bandwidth` to score a fixed grid of any length. This
chooses a bandwidth for the link. It does not replace the estimation
exponent `r`.

## Usage

``` r
BandwidthGridSearch(
  fit,
  criterion = c("McF.R2", "accuracy", "precision", "loo.logLik"),
  n.bandwidth = 50,
  bandwidth = NULL
)
```

## Arguments

- fit:

  a fitted `semiBRM` object.

- criterion:

  `"McF.R2"`, `"accuracy"`, `"precision"`, or `"loo.logLik"`. McFadden's
  pseudo R-squared uses the trimmed sample in both the model and the
  null log-likelihood. Accuracy and precision are computed from a 0.5
  threshold on a table that always has classes 0 and 1. `"loo.logLik"`
  is the trimmed leave-one-out log-likelihood and is the criterion used
  by
  [`select_bandwidth`](https://henrykye.com/semiBRM/reference/select_bandwidth.md).

- n.bandwidth:

  size of the log-spaced grid. Ignored when `bandwidth` is supplied.

- bandwidth:

  optional numeric vector of bandwidths to score.

## Value

A list with `bandwidth.best`, `criterion.value`, `criterion`, and the
scoreboard `bandwidth`.

## Examples

``` r
set.seed(1)
n <- 60
x1 <- rnorm(n)
y <- as.integer(x1 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
BandwidthGridSearch(fit, bandwidth = c(0.4, 0.8))
#> $bandwidth.best
#> [1] 0.8
#> 
#> $criterion.value
#> [1] 0.0478201
#> 
#> $criterion
#> [1] "McF.R2"
#> 
#> $bandwidth
#>   bandwidth      value
#> 1       0.4 0.02830802
#> 2       0.8 0.04782010
#> 
```
