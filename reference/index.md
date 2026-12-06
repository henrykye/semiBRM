# Package index

## Model Fitting

Fit a Klein-Spady single-index binary response model.

- [`semiBRM()`](https://henrykye.com/semiBRM/reference/semiBRM.md) :
  Semiparametric binary response model
- [`semiBRM-package`](https://henrykye.com/semiBRM/reference/semiBRM-package.md)
  : Semiparametric Binary Response Models
- [`get_num_threads()`](https://henrykye.com/semiBRM/reference/get_num_threads.md)
  : Get the number of threads
- [`set_num_threads()`](https://henrykye.com/semiBRM/reference/set_num_threads.md)
  : Set the number of threads

## Inference & Marginal Effects

Coefficients, variance, intervals, and marginal effects.

- [`coef(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/coef.semiBRM.md)
  : Coefficients
- [`vcov(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/vcov.semiBRM.md)
  : Variance-covariance matrix
- [`confint(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/confint.semiBRM.md)
  : Confidence intervals
- [`summary(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/summary.semiBRM.md)
  : Summary of a semiBRM fit
- [`logLik(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/logLik.semiBRM.md)
  : Log-likelihood
- [`nobs(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/nobs.semiBRM.md)
  : Number of observations
- [`MarginalEffects()`](https://henrykye.com/semiBRM/reference/MarginalEffects.md)
  : Marginal effects

## Predictions & Diagnostics

Predictions, residuals, the link plot, and the model frame.

- [`predict(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/predict.semiBRM.md)
  : Predict conditional probabilities or the index
- [`fitted(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/fitted.semiBRM.md)
  : Fitted probabilities
- [`residuals(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/residuals.semiBRM.md)
  : Residuals
- [`plot(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/plot.semiBRM.md)
  : Plot the estimated link against probit and logit
- [`formula(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  [`terms(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  [`model.frame(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  [`model.matrix(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  [`na.action(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  [`update(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-model-frame.md)
  : Formula, terms, model frame, and model matrix
- [`TrimmingIndicator()`](https://henrykye.com/semiBRM/reference/TrimmingIndicator.md)
  : Trimming indicator

## Bandwidth Selection

Kernel bandwidths and the leave-one-out Gaussian smoother.

- [`select_bandwidth()`](https://henrykye.com/semiBRM/reference/select_bandwidth.md)
  : Leave-one-out bandwidth for the link
- [`BandwidthGridSearch()`](https://henrykye.com/semiBRM/reference/BandwidthGridSearch.md)
  : Bandwidth grid search
- [`GaussianNadarayaWatsonEstimator()`](https://henrykye.com/semiBRM/reference/GaussianNadarayaWatsonEstimator.md)
  : Nadaraya-Watson estimator with a Gaussian kernel

## Tidy & Ecosystem Integration

broom, insight, and marginaleffects methods.

- [`tidy(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-tidy.md)
  [`glance(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-tidy.md)
  [`augment(`*`<semiBRM>`*`)`](https://henrykye.com/semiBRM/reference/semiBRM-tidy.md)
  : Tidy a semiBRM fit
