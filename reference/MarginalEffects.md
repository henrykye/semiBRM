# Marginal effects

Finite-difference effects of one regressor on the semiparametric
conditional probability. Standard errors are an influence-function
approximation: they combine heterogeneity of the individual effects,
kernel uncertainty in the link, and uncertainty in the slope ratios.

## Usage

``` r
MarginalEffects(
  fit,
  variable,
  delta,
  p.cutoffs = NULL,
  h = NULL,
  trimming = FALSE,
  se = c("influence", "bootstrap"),
  nboot = 50L
)
```

## Arguments

- fit:

  a fitted `semiBRM` object.

- variable:

  column index or name of the regressor to shift.

- delta:

  size of the shift in the regressor's own units.

- p.cutoffs:

  optional probabilities that split the sample into quantile groups of
  `variable`. `NULL` returns the average effect.

- h:

  optional bandwidth. The default is the Silverman \\n^{-1/5}\\ rule.
  `"cv"` uses
  [`select_bandwidth`](https://henrykye.com/semiBRM/reference/select_bandwidth.md)
  and does not replace the estimation exponent `r`.

- trimming:

  if `TRUE`, average only over index points inside the fit's trimming
  quantiles (`fit$trimming.level`, not the bandwidth exponent).

- se:

  `"influence"` (the default) is the influence-function standard error.
  `"bootstrap"` is the pairs bootstrap used by
  [`vcov.semiBRM`](https://henrykye.com/semiBRM/reference/vcov.semiBRM.md).
  The point estimate does not change. Bootstrap replications use the
  resolved `h` and do not rerun cross-validation.

- nboot:

  number of bootstrap replications when `se = "bootstrap"`.

## Value

A named vector with `Marg.Eff` and `Std.Err`, or a matrix with one row
per quantile group.

## Examples

``` r
set.seed(1)
n <- 70
x1 <- rnorm(n)
x2 <- rnorm(n)
y <- as.integer(x1 - 0.5 * x2 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1 + x2, control = list(iterlim = 12))
MarginalEffects(fit, "x1", delta = 0.1, trimming = TRUE)
#>    Marg.Eff     Std.Err 
#> 0.025903782 0.004124386 
```
