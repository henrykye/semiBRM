# semiBRM 0.1.0

## CRAN modernization

* Removed the deprecated `CXX_STD = CXX11` flag and the RcppArmadillo dependency.
* The OpenMP thread count is chosen in `.onLoad()`, capped by `OMP_THREAD_LIMIT` and `_R_CHECK_LIMIT_CORES_`, and passed as `num_threads()` instead of changing the global OpenMP setting.
* Leave-one-out kernels no longer copy an \(O(N^2)\) submatrix. Kernel underflow is protected, and C++ errors use `Rcpp::stop()`.
* The Klein-Spady criterion has an analytical score. `vcov()` returns the conditional-centered asymptotic variance, with Hessian, sandwich, and bootstrap alternatives.
* `MarginalEffects()` trims with `trimming.level` and returns influence-function standard errors.
* `predict()` matches `predict.glm()`: a numeric vector by default, `type = "response"` or `"link"`, and a `fit` / `se.fit` list when `se.fit = TRUE`.
* Formula fits honor factors, `na.action`, and `subset`. `normalize` and `sign` choose the anchor coefficient.
* Added `confint`, `logLik`, `nobs`, `residuals`, `fitted`, `summary`, `print`, `plot`, and the model-frame methods, plus `tidy()`, `glance()`, and `augment()`.
* Added a vignette, a testthat edition-3 suite, and a GitHub Actions `R-CMD-check` workflow.

# semiBRM 0.0.1

## The 1st release to CRAN

* This offers a general framework to implement semiparametric binary response models in R.
