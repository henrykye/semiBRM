# Predict conditional probabilities or the index

Predict conditional probabilities or the index

## Usage

``` r
# S3 method for class 'semiBRM'
predict(
  object,
  newdata = NULL,
  type = c("response", "link"),
  se.fit = FALSE,
  h = NULL,
  se = c("analytic", "bootstrap"),
  nboot = 50L,
  ...
)
```

## Arguments

- object:

  a fitted `semiBRM` object.

- newdata:

  an optional data frame or matrix. Omitted rows of the original fit are
  not rebuilt; pass the estimation design to `newdata` to score those
  rows again.

- type:

  `"response"` for \\P(Y=1 \mid x)\\ or `"link"` for the single index
  \\x'\hat\beta\\.

- se.fit:

  if `TRUE`, return a list with `fit`, `se.fit`, and `in.support`. With
  `se = "analytic"` (the default), response standard errors add the
  kernel variance of the Nadaraya-Watson regression to the delta-method
  variance from
  [`vcov.semiBRM`](https://henrykye.com/semiBRM/reference/vcov.semiBRM.md).
  Link standard errors are the delta-method standard errors of the
  index. The normalized coefficient has variance 0. `se = "bootstrap"`
  replaces those standard errors with the pairs bootstrap used by
  `vcov(..., type = "bootstrap")`. The bootstrap spread is not added to
  the analytic kernel variance.

- h:

  optional bandwidth for `type = "response"`, or `"cv"` for
  [`select_bandwidth`](https://henrykye.com/semiBRM/reference/select_bandwidth.md).
  `se` is used only when `se.fit = TRUE`.

- se:

  `"analytic"` or `"bootstrap"`. Used only when `se.fit = TRUE`.

- nboot:

  number of bootstrap replications when `se = "bootstrap"`.

- ...:

  unused. A defunct `boot.se` argument produces a warning.

## Value

A numeric vector, or a list when `se.fit = TRUE`.

## Examples

``` r
set.seed(1)
n <- 60
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
d$y <- as.integer(d$x1 - 0.5 * d$x2 + rnorm(n) > 0)
fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 8))
head(predict(fit))
#> [1] 0.2782873 0.4317104 0.2337027 0.8782170 0.7727329 0.2334253
head(predict(fit, type = "link"))
#> [1] -2.8516999  0.2200016 -1.4747144  1.5693351  1.0181960 -0.9953960
predict(fit, newdata = d[1:2, ], se.fit = TRUE)
#> $fit
#> [1] 0.1989401 0.4556943
#> 
#> $se.fit
#> [1] 0.25276986 0.08638356
#> 
#> $in.support
#> [1] FALSE  TRUE
#> 
```
