# Semiparametric binary response model

Quasi-maximum likelihood for the Klein and Spady (1993) single-index
binary response model. The intercept is omitted. One continuous
regressor, selected by `normalize`, is fixed at \\\pm 1\\ (`sign`); the
remaining coefficients are ratios to that regressor.

## Usage

``` r
semiBRM(x, ...)

# Default S3 method
semiBRM(x, y, r = 1/6.01, tau = 0.025, normalize = 1L, sign = "auto", ...)

# S3 method for class 'formula'
semiBRM(
  formula,
  data,
  subset,
  na.action = na.omit,
  r = 1/6.01,
  tau = 0.025,
  normalize = 1L,
  sign = "auto",
  ...
)
```

## Arguments

- x:

  a numeric design matrix, or a formula.

- ...:

  further arguments passed to
  [`maxLik`](https://rdrr.io/pkg/maxLik/man/maxLik.html), including
  `control`.

- y:

  a binary response: 0/1 numeric, logical, or a two-level factor. For a
  factor, the second level is the success class, as in
  [`glm`](https://rdrr.io/r/stats/glm.html).

- r:

  positive exponent in the estimation bandwidth \\h = 1.06 \sigma(v)
  n^{-r}\\. The default `1/6.01` is the Silverman exponent used for
  \\\sqrt{n}\\-consistent slope ratios.

- tau:

  trimming level passed to
  [`TrimmingIndicator`](https://henrykye.github.io/semiBRM/reference/TrimmingIndicator.md).
  The pilot step trims on the continuous columns of `x`; the primary
  step trims on the pilot index. The default `0.025` keeps the central
  95 percent of that index.

- normalize:

  column index or name of the continuous regressor whose coefficient is
  normalized. The default is the first column.

- sign:

  normalization sign. `"auto"` matches the sign of a probit pilot so the
  index points the same way as the probit fit. `"positive"` and `1` fix
  the anchor coefficient at \\+1\\; `"negative"` and \\-1\\ fix it at
  \\-1\\.

- formula:

  a model formula. The intercept is dropped.

- data:

  a data frame containing the variables in `formula`.

- subset:

  an optional expression selecting rows of `data`.

- na.action:

  a function that handles missing values. The default is
  [`na.omit`](https://rdrr.io/r/stats/na.fail.html).

## Value

An object of class `semiBRM`.
[`coef()`](https://rdrr.io/r/stats/coef.html) returns the full
coefficient vector, including the normalized anchor. `estimate` stores
the free coefficients only.

## Details

Estimation is two-step, as in Klein and Spady (1993). A pilot fit is
trimmed on the raw continuous covariates. The primary fit is trimmed on
the pilot index and is maximized by BFGS with an analytical score. The
bandwidth is recomputed from the current index at every trial value, and
the score accounts for that dependence.

The anchor regressor must be continuous. Binary and factor columns are
legal as free regressors, but not as the normalizing variable.

## References

(Klein and Spady 1993)

Klein RW, Spady RH (1993). “An efficient semiparametric estimator for
binary response models.” *Econometrica*, **61**(2), 387–421.
<https://doi.org/10.2307/2951556>.

## See also

[MarginalEffects](https://henrykye.github.io/semiBRM/reference/MarginalEffects.md),
[BandwidthGridSearch](https://henrykye.github.io/semiBRM/reference/BandwidthGridSearch.md),
[vcov.semiBRM](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md)

## Examples

``` r
set.seed(1)
n <- 80
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
# Heteroskedastic errors, so a probit or logit link is misspecified.
d$y <- as.integer(d$x1 - 0.5 * d$x2 + rnorm(n) * (0.4 + abs(d$x1)) > 0)
fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 12))
coef(fit)
#>         x1         x2 
#>  1.0000000 -0.8612842 
b <- coef(glm(y ~ x1 + x2, family = binomial(link = "probit"), data = d))
c(x1 = 1, x2 = unname(b["x2"] / b["x1"]))
#>        x1        x2 
#>  1.000000 -1.255653 
head(predict(fit))
#> [1] 0.4275849 0.5966946 0.2136335 0.9081121 0.4420308 0.2191148
```
