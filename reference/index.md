# Package index

## Model Fitting

Fit a Klein-Spady single-index binary response model.

- [`semiBRM()`](https://henrykye.github.io/semiBRM/reference/semiBRM.md)
  : Semiparametric binary response model
- [`semiBRM-package`](https://henrykye.github.io/semiBRM/reference/semiBRM-package.md)
  : Semiparametric Binary Response Models
- [`get_num_threads()`](https://henrykye.github.io/semiBRM/reference/get_num_threads.md)
  : Get the number of threads
- [`set_num_threads()`](https://henrykye.github.io/semiBRM/reference/set_num_threads.md)
  : Set the number of threads

## Inference & Marginal Effects

Coefficients, variance, intervals, and marginal effects.

- [`coef(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/coef.semiBRM.md)
  : Coefficients
- [`vcov(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/vcov.semiBRM.md)
  : Variance-covariance matrix
- [`confint(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/confint.semiBRM.md)
  : Confidence intervals
- [`summary(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/summary.semiBRM.md)
  : Summary of a semiBRM fit
- [`logLik(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/logLik.semiBRM.md)
  : Log-likelihood
- [`nobs(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/nobs.semiBRM.md)
  : Number of observations
- [`MarginalEffects()`](https://henrykye.github.io/semiBRM/reference/MarginalEffects.md)
  : Marginal effects

## Predictions & Diagnostics

Predictions, residuals, the link plot, and the model frame.

- [`predict(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/predict.semiBRM.md)
  : Predict conditional probabilities or the index
- [`fitted(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/fitted.semiBRM.md)
  : Fitted probabilities
- [`residuals(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/residuals.semiBRM.md)
  : Residuals
- [`plot(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/plot.semiBRM.md)
  : Plot the estimated link against probit and logit
- [`formula(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  [`terms(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  [`model.frame(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  [`model.matrix(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  [`na.action(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  [`update(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-model-frame.md)
  : Formula, terms, model frame, and model matrix
- [`TrimmingIndicator()`](https://henrykye.github.io/semiBRM/reference/TrimmingIndicator.md)
  : Trimming indicator

## Bandwidth Selection

Kernel bandwidths and the leave-one-out Gaussian smoother.

- [`BandwidthGridSearch()`](https://henrykye.github.io/semiBRM/reference/BandwidthGridSearch.md)
  : Bandwidth grid search
- [`GaussianNadarayaWatsonEstimator()`](https://henrykye.github.io/semiBRM/reference/GaussianNadarayaWatsonEstimator.md)
  : Nadaraya-Watson estimator with a Gaussian kernel

## Tidy & Ecosystem Integration

broom, insight, and marginaleffects methods.

- [`tidy(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-tidy.md)
  [`glance(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-tidy.md)
  [`augment(`*`<semiBRM>`*`)`](https://henrykye.github.io/semiBRM/reference/semiBRM-tidy.md)
  : Tidy a semiBRM fit
