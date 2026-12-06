# Klein-Spady estimation versus probit and logit

Klein and Spady (1993) estimate a binary single-index model without
assuming the shape of the link. `semiBRM` fits that estimator with the
same formula interface as [`glm()`](https://rdrr.io/r/stats/glm.html),
and returns coefficients, a variance matrix, predictions, and marginal
effects in the same shapes.

The intercept is not identified. One continuous regressor is normalized
to \pm 1, and the other coefficients are ratios to that regressor. On a
normal-error design, probit estimates the same ratios. The comparison
below uses heteroskedastic errors, where a probit or logit link is
misspecified and the estimated link can bend away from either curve.

## Fit

``` r

n <- 160
x1 <- rnorm(n)
x2 <- rnorm(n)
err <- rnorm(n) * (0.35 + abs(x1))
y <- as.integer(x1 - 0.5 * x2 + err > 0)
d <- data.frame(y, x1, x2)

# iterlim keeps the vignette within a few seconds. Raise it for a real fit.
ks <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 15))
probit <- glm(y ~ x1 + x2, family = binomial(link = "probit"), data = d)
logit <- glm(y ~ x1 + x2, family = binomial(link = "logit"), data = d)

summary(ks)
#> Semiparametric binary response model (Klein-Spady)
#> 
#> Call:
#> semiBRM.formula(formula = y ~ x1 + x2, data = d, control = list(iterlim = 15))
#> 
#> Variance: asymptotic
#> 
#>    Estimate Std. Error z value Pr(>|z|)   
#> x1   1.0000                               
#> x2  -0.7615     0.2800  -2.719  0.00654 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Log-likelihood: -85.82   n: 160   free parameters: 1
#> Optimizer: successful convergence  (code 0, 9 iterations)
#> Anchor 'x1' is normalized to 1. Free coefficients are ratios to that anchor.
```

The anchor coefficient is fixed, so its standard error is blank. Free
coefficients are ratios. Dividing the probit slopes by the probit
coefficient on `x1` puts that fit on the same scale:

``` r

b_probit <- coef(probit)
c(x1 = 1, x2 = unname(b_probit["x2"] / b_probit["x1"]))
#>        x1        x2 
#>  1.000000 -0.875186
coef(ks)
#>         x1         x2 
#>  1.0000000 -0.7615377
```

## Predictions and the link

[`predict()`](https://rdrr.io/r/stats/predict.html) returns a numeric
vector of conditional probabilities. `type = "link"` returns the index,
and `se.fit = TRUE` adds standard errors, as
[`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html) does.

``` r

head(predict(ks))
#> [1] 0.4428373 0.5536223 0.2808345 0.6854290 0.3916393 0.8618339
head(predict(ks, type = "link"))
#> [1] -0.4964069  0.2180487 -1.2809227  0.7832146 -0.6913085  1.8585448
str(predict(ks, se.fit = TRUE)[c("fit", "se.fit")])
#> List of 2
#>  $ fit   : num [1:160] 0.443 0.554 0.281 0.685 0.392 ...
#>  $ se.fit: Named num [1:160] 0.0613 0.0734 0.0957 0.073 0.0569 ...
#>   ..- attr(*, "names")= chr [1:160] "1" "2" "3" "4" ...
```

The plot compares the estimated nonparametric link with probit and logit
curves fitted to the same index.

``` r

plot(ks)
```

![Estimated Klein-Spady link with probit and logit curves on the same
index.](semiBRM_files/figure-html/link-1.png)

## Marginal effects

[`MarginalEffects()`](https://henrykye.com/semiBRM/reference/MarginalEffects.md)
reports a finite-difference average effect and an influence-function
standard error. `delta = 0.1` shifts `x2` by a tenth of a unit, so this
effect is about a tenth of the per-unit slope from
[`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html),
which uses the same coefficient vector and variance matrix.

``` r

MarginalEffects(ks, variable = "x2", delta = 0.1, trimming = TRUE)
#>     Marg.Eff      Std.Err 
#> -0.013726738  0.004847355
```

``` r

marginaleffects::avg_slopes(ks, variables = "x2", newdata = d)
#> 
#>  Estimate Std. Error     z Pr(>|z|)    S  2.5 %  97.5 %
#>    -0.127     0.0365 -3.48   <0.001 10.9 -0.198 -0.0554
#> 
#> Term: x2
#> Type: response
#> Comparison: dY/dX
```

## Bandwidth

Slope estimation uses the Silverman rule with exponent `r` (default
`1/6.01`). Probabilities and marginal effects use a separate rule with
exponent `1/5`.
[`select_bandwidth()`](https://henrykye.com/semiBRM/reference/select_bandwidth.md)
picks that link bandwidth by maximizing the trimmed leave-one-out
log-likelihood on a fixed log grid. `h = "cv"` passes the choice into
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
[`MarginalEffects()`](https://henrykye.com/semiBRM/reference/MarginalEffects.md).
It does not change `r`.

``` r

head(predict(ks, h = "cv"))
#> [1] 0.4460930 0.5498062 0.2569139 0.6989349 0.3895952 0.8566828
```

[`BandwidthGridSearch()`](https://henrykye.com/semiBRM/reference/BandwidthGridSearch.md)
scores a grid on the trimmed leave-one-out fit. McFadden’s pseudo
R-squared remains the default. `"loo.logLik"` is the criterion behind
[`select_bandwidth()`](https://henrykye.com/semiBRM/reference/select_bandwidth.md).
The default grid is log-spaced, so a supplied grid is only needed when
you want particular candidates.

``` r

BandwidthGridSearch(ks, criterion = "McF.R2", bandwidth = c(0.35, 0.7, 1.2))
#> $bandwidth.best
#> [1] 0.35
#> 
#> $criterion.value
#> [1] 0.1656407
#> 
#> $criterion
#> [1] "McF.R2"
#> 
#> $bandwidth
#>   bandwidth     value
#> 1      0.35 0.1656407
#> 2      0.70 0.1545110
#> 3      1.20 0.1214219
```

`se = "bootstrap"` on
[`MarginalEffects()`](https://henrykye.com/semiBRM/reference/MarginalEffects.md)
and on `predict(..., se.fit = TRUE)` refits the pairs bootstrap already
used by `vcov(..., type = "bootstrap")`. The default standard errors
stay the influence function and the analytic kernel-plus-delta-method
calculation. The bootstrap uses the bandwidth you pass and does not run
the cross-validation again. `boot.se` remains defunct.

## broom

`tidy()`, `glance()`, and `augment()` are the generics broom and
modelsummary call. The anchor coefficient has no standard error, because
it is normalized. `augment()` adds the fitted probability, the response
residual, and the index.

``` r

broom::tidy(ks, conf.int = TRUE)
#>   term   estimate std.error statistic     p.value  conf.low  conf.high
#> 1   x1  1.0000000        NA        NA          NA        NA         NA
#> 2   x2 -0.7615377 0.2800301 -2.719485 0.006538366 -1.310387 -0.2126888
broom::glance(ks)
#>      logLik      AIC      BIC nobs df df.residual n.trim   tau
#> 1 -85.82113 173.6423 176.7174  160  1         159    152 0.025
head(broom::augment(ks))
#>            x1          x2   .fitted     .resid     .index y
#> 1 -0.02812217  0.61491990 0.4428373 -0.4428373 -0.4964069 0
#> 2 -0.46408330 -0.89572976 0.5536223 -0.5536223  0.2180487 0
#> 3 -0.57531297  0.92655911 0.2808345 -0.2808345 -1.2809227 0
#> 4  1.13630951  0.46366038 0.6854290  0.3145710  0.7832146 1
#> 5 -0.66995703  0.02803732 0.3916393  0.6083607 -0.6913085 1
#> 6  1.33047696 -0.69342305 0.8618339  0.1381661  1.8585448 1
```

## Side-by-side table

Probit and logit include an intercept; the semiparametric fit does not.
`modelsummary()` lines the slope ratios up through `tidy()`.

``` r

modelsummary::modelsummary(
  list(Probit = probit, Logit = logit, `Klein-Spady` = ks),
  output = "data.frame",
  stars = FALSE
)
#>         part        term statistic  Probit   Logit Klein-Spady
#> 1  estimates (Intercept)  estimate   0.034   0.078            
#> 2  estimates (Intercept) std.error (0.111) (0.186)            
#> 3  estimates          x1  estimate   0.627   1.077       1.000
#> 4  estimates          x1 std.error (0.131) (0.236)            
#> 5  estimates          x2  estimate  -0.549  -0.928      -0.762
#> 6  estimates          x2 std.error (0.127) (0.225)     (0.280)
#> 7        gof    Num.Obs.               160     160         160
#> 8        gof         AIC             177.9   177.7       173.6
#> 9        gof         BIC             187.1   186.9       176.7
#> 10       gof    Log.Lik.           -85.949 -85.831     -85.821
#> 11       gof           F            18.485  15.648            
#> 12       gof        RMSE              0.42    0.42            
#> 13       gof      n.trim                                   152
#> 14       gof         tau                                 0.025
```
