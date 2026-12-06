# Changelog

## semiBRM 0.1.0

Initial CRAN release.

### CRAN modernization

- Raised the R dependency to 4.5.0, matching the oldest R in the
  `R-CMD-check` matrix (`oldrel-1`), and set minimum versions on the
  current CRAN lines of the Imports and Suggests packages.
- [`marginaleffects::get_predict()`](https://rdrr.io/pkg/marginaleffects/man/get_predict.html)
  follows marginaleffects 1.0: `rowid` is returned only when `newdata`
  already has that column.
- Expanded the README, vignette, and examples: a heteroskedastic link
  versus probit and logit, predictions, marginal effects, the link plot,
  bandwidth choice, and broom.
- GitHub Actions uses `actions/checkout@v6` and the current
  r-lib/actions v2 check matrix.
- Removed the deprecated `CXX_STD = CXX11` flag and the RcppArmadillo
  dependency.
- The OpenMP thread count is chosen in `.onLoad()`, capped by
  `OMP_THREAD_LIMIT` and `_R_CHECK_LIMIT_CORES_`, and passed as
  `num_threads()` instead of changing the global OpenMP setting.
- Leave-one-out kernels no longer copy an (O(N^2)) submatrix. Kernel
  underflow is protected, and C++ errors use `Rcpp::stop()`.
- The Klein-Spady criterion has an analytical score.
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the
  conditional-centered asymptotic variance, with Hessian, sandwich, and
  bootstrap alternatives.
- [`MarginalEffects()`](https://henrykye.github.io/semiBRM/reference/MarginalEffects.md)
  trims with `trimming.level` and returns influence-function standard
  errors.
- [`predict()`](https://rdrr.io/r/stats/predict.html) matches
  [`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html): a numeric
  vector by default, `type = "response"` or `"link"`, and a `fit` /
  `se.fit` list when `se.fit = TRUE`.
- Formula fits honor factors, `na.action`, and `subset`. `normalize` and
  `sign` choose the anchor coefficient.
- Added `confint`, `logLik`, `nobs`, `residuals`, `fitted`, `summary`,
  `print`, `plot`, and the model-frame methods, plus `tidy()`,
  `glance()`, and `augment()`.
- Added a vignette, a testthat edition-3 suite, and a GitHub Actions
  `R-CMD-check` workflow.

## semiBRM 0.0.1

### Development snapshot

- Unpublished prototype of a semiparametric binary response model. Not
  released on CRAN.
