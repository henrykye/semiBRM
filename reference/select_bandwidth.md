# Leave-one-out bandwidth for the link

Chooses the Gaussian bandwidth that maximizes the trimmed leave-one-out
log-likelihood on the fitted index. The grid is `n` log-spaced points on
\\\[h_0/3, 3 h_0\]\\, where \\h_0\\ is the Silverman \\n^{-1/5}\\
bandwidth. [`predict()`](https://rdrr.io/r/stats/predict.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
[`MarginalEffects()`](https://henrykye.com/semiBRM/reference/MarginalEffects.md)
accept `h = "cv"` as a shorthand for this choice. It does not replace
the estimation exponent `r`.

## Usage

``` r
select_bandwidth(fit, n = 21L)
```

## Arguments

- fit:

  a fitted `semiBRM` object.

- n:

  number of log-spaced bandwidths.

## Value

The list returned by
[`BandwidthGridSearch`](https://henrykye.com/semiBRM/reference/BandwidthGridSearch.md)
with `criterion = "loo.logLik"`. `bandwidth.best` is the selected
bandwidth.

## Examples

``` r
set.seed(1)
n <- 60
x1 <- rnorm(n)
y <- as.integer(x1 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
select_bandwidth(fit, n = 5)$bandwidth.best
#> [1] 0.6922901
```
