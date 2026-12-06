# Semiparametric Binary Response Models

Semiparametric single-index binary response models following Klein and
Spady (1993) . The link function is estimated by a leave-one-out
Gaussian Nadaraya-Watson kernel, and the slope ratios are estimated by
Klein-Spady quasi-maximum likelihood.

## Details

The package is aimed at the same workflow as
[`glm`](https://rdrr.io/r/stats/glm.html)`(..., family = binomial())`: a
formula interface, `coef`, `vcov`, `predict`, `confint`, and marginal
effects. The intercept is not identified and is omitted. One continuous
regressor is normalized to \\\pm 1\\; the remaining coefficients are
ratios to that regressor.

Default bandwidths follow an adjusted Silverman rule. Coefficient
estimation uses \\h = 1.06 \sigma(v) n^{-r}\\ with \\r = 1/6.01\\.
Fitted probabilities, prediction, marginal effects, and the asymptotic
variance use the usual \\n^{-1/5}\\ rule of thumb.

Computation is done in C++ through Rcpp, with optional OpenMP
multithreading. The thread count is chosen when the package is loaded
and respects `OMP_THREAD_LIMIT` and `_R_CHECK_LIMIT_CORES_`.

## References

Klein RW, Spady RH (1993). “An efficient semiparametric estimator for
binary response models.” *Econometrica*, **61**(2), 387–421.
<https://doi.org/10.2307/2951556>.

## See also

Useful links:

- <https://henrykye.com/semiBRM/>

- <https://github.com/henrykye/semiBRM>

- Report bugs at <https://github.com/henrykye/semiBRM/issues>

## Author

Henry Kye <henrykye301@gmail.com>
