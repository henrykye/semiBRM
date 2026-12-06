# semiBRM: Semiparametric Binary Response Models

**semiBRM** fits the Klein and Spady (1993) single-index binary response
model. The link is estimated by a leave-one-out Gaussian Nadaraya-Watson
kernel, and the slope ratios are estimated by quasi-maximum likelihood.
The formula interface follows
[`glm()`](https://rdrr.io/r/stats/glm.html).

The intercept is not identified. One continuous regressor is normalized
to $`\pm 1`$ (`normalize` chooses the column; `sign` chooses the sign,
or `"auto"` aligns it with a probit pilot). The remaining coefficients
are ratios to that anchor.

Computation is in C++ through [Rcpp](https://www.rcpp.org/), with
optional OpenMP. The thread count is set when the package loads and
respects `OMP_THREAD_LIMIT` and `_R_CHECK_LIMIT_CORES_`.

## Installation

The development version can be installed from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("henrykye/semiBRM")
```

## A misspecified link

The design below has heteroskedastic errors, so probit and logit are the
wrong link. `iterlim` is kept small so the example finishes quickly;
raise it for a real fit. Divide a parametric slope by its coefficient on
`x1` to put it on the same ratio scale as `semiBRM`.

``` r

n <- 120
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
d$y <- as.integer(d$x1 - 0.5 * d$x2 + rnorm(n) * (0.35 + abs(d$x1)) > 0)

fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 15))
probit <- glm(y ~ x1 + x2, family = binomial(link = "probit"), data = d)
logit <- glm(y ~ x1 + x2, family = binomial(link = "logit"), data = d)

coef(fit)
#>         x1         x2 
#>  1.0000000 -0.6021575
b_probit <- coef(probit)
c(x1 = 1, x2 = unname(b_probit["x2"] / b_probit["x1"]))
#>        x1        x2 
#>  1.000000 -0.781727
b_logit <- coef(logit)
c(x1 = 1, x2 = unname(b_logit["x2"] / b_logit["x1"]))
#>         x1         x2 
#>  1.0000000 -0.7496037
```

The anchor coefficient is fixed, so
[`summary()`](https://rdrr.io/r/base/summary.html) leaves its standard
error blank.

``` r

summary(fit)
#> Semiparametric binary response model (Klein-Spady)
#> 
#> Call:
#> semiBRM.formula(formula = y ~ x1 + x2, data = d, control = list(iterlim = 15))
#> 
#> Variance: asymptotic
#> 
#>    Estimate Std. Error z value Pr(>|z|)    
#> x1   1.0000                                
#> x2  -0.6022     0.1529  -3.939 8.17e-05 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood: -60.97   n: 120   free parameters: 1
#> Optimizer: successful convergence  (code 0, 17 iterations)
#> Anchor 'x1' is normalized to 1. Free coefficients are ratios to that anchor.
```

## Predictions, effects, and the link

[`predict()`](https://rdrr.io/r/stats/predict.html) matches
[`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html): a numeric
vector of conditional probabilities by default, the index when
`type = "link"`, and a list with `fit` and `se.fit` when
`se.fit = TRUE`.

``` r

head(predict(fit))
#> [1] 0.4515666 0.3201086 0.3171464 0.9324803 0.7152831 0.1849616
head(predict(fit, type = "link"))
#> [1] -0.3217878 -0.6250775 -0.7064180  1.7034021  0.3898384 -1.2496057
str(predict(fit, se.fit = TRUE)[c("fit", "se.fit")])
#> List of 2
#>  $ fit   : num [1:120] 0.452 0.32 0.317 0.932 0.715 ...
#>  $ se.fit: Named num [1:120] 0.0739 0.1069 0.068 0.0492 0.0578 ...
#>   ..- attr(*, "names")= chr [1:120] "1" "2" "3" "4" ...
```

[`MarginalEffects()`](https://henrykye.github.io/semiBRM/reference/MarginalEffects.md)
is a finite-difference average effect with an influence-function
standard error. `delta = 0.1` is a tenth of a unit, so the reported
effect is about a tenth of a per-unit slope.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
estimated link against probit and logit curves on the same index.

``` r

MarginalEffects(fit, variable = "x2", delta = 0.1, trimming = TRUE)
#>     Marg.Eff      Std.Err 
#> -0.014207483  0.003187801
plot(fit)
```

![Estimated Klein-Spady link with probit and logit curves on the same
index.](reference/figures/README-link-1.png)

## Bandwidth

The fit uses the Silverman bandwidth.
[`BandwidthGridSearch()`](https://henrykye.github.io/semiBRM/reference/BandwidthGridSearch.md)
scores a fixed grid by McFadden’s pseudo R-squared on the trimmed
sample.

``` r

BandwidthGridSearch(fit, criterion = "McF.R2", bandwidth = c(0.4, 0.8, 1.2))
#> $bandwidth.best
#> [1] 0.4
#> 
#> $criterion.value
#> [1] 0.2073052
#> 
#> $criterion
#> [1] "McF.R2"
#> 
#> $bandwidth
#>   bandwidth     value
#> 1       0.4 0.2073052
#> 2       0.8 0.1915497
#> 3       1.2 0.1423515
```

## broom and marginaleffects

[`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
are the tables `modelsummary` prints. `augment()` adds the fitted
probability, the residual, and the index.
[`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html)
uses the same coefficient vector and variance matrix.

``` r

broom::tidy(fit, conf.int = TRUE)
#>   term   estimate std.error statistic      p.value   conf.low  conf.high
#> 1   x1  1.0000000        NA        NA           NA         NA         NA
#> 2   x2 -0.6021575  0.152857 -3.939351 8.170242e-05 -0.9017517 -0.3025632
broom::glance(fit)
#>      logLik      AIC     BIC nobs df df.residual n.trim   tau
#> 1 -60.97425 123.9485 126.736  120  1         119    114 0.025
head(broom::augment(fit))
#>           x1         x2   .fitted     .resid     .index y
#> 1 -0.6264538 -0.5059575 0.4515666  0.5484334 -0.3217878 1
#> 2  0.1836433  1.3430388 0.3201086  0.6798914 -0.6250775 1
#> 3 -0.8356286 -0.2145794 0.3171464 -0.3171464 -0.7064180 0
#> 4  1.5952808 -0.1795565 0.9324803 -0.9324803  1.7034021 0
#> 5  0.3295078 -0.1001907 0.7152831  0.2847169  0.3898384 1
#> 6 -0.8204684  0.7126663 0.1849616 -0.1849616 -1.2496057 0
marginaleffects::avg_slopes(fit, variables = "x2")
#> 
#>  Estimate Std. Error     z Pr(>|z|)    S  2.5 %  97.5 %
#>    -0.137     0.0248 -5.51   <0.001 24.7 -0.185 -0.0881
#> 
#> Term: x2
#> Type: response
#> Comparison: dY/dX
```

``` r

modelsummary::modelsummary(
  list(Probit = probit, Logit = logit, `Klein-Spady` = fit),
  output = "data.frame",
  stars = FALSE
)
#>         part        term statistic  Probit   Logit Klein-Spady
#> 1  estimates (Intercept)  estimate   0.156   0.284            
#> 2  estimates (Intercept) std.error (0.132) (0.228)            
#> 3  estimates          x1  estimate   0.824   1.483       1.000
#> 4  estimates          x1 std.error (0.178) (0.331)            
#> 5  estimates          x2  estimate  -0.644  -1.112      -0.602
#> 6  estimates          x2 std.error (0.149) (0.272)     (0.153)
#> 7        gof    Num.Obs.               120     120         120
#> 8        gof         AIC             123.6   122.8       123.9
#> 9        gof         BIC             131.9   131.1       126.7
#> 10       gof    Log.Lik.           -58.786 -58.377     -60.974
#> 11       gof           F            15.703  13.521            
#> 12       gof        RMSE              0.40    0.40            
#> 13       gof      n.trim                                   114
#> 14       gof         tau                                 0.025
```

See
[`vignette("semiBRM")`](https://henrykye.github.io/semiBRM/articles/semiBRM.md)
for the same comparison with a short discussion of the normalization.

## References

Klein, R. W., & Spady, R. H. (1993). An efficient semiparametric
estimator for binary response models. *Econometrica*, *61*(2), 387-421.
<https://doi.org/10.2307/2951556>
