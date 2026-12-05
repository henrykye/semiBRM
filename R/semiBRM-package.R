#' Semiparametric Binary Response Models
#'
#' Semiparametric single-index binary response models following
#' \insertCite{klein1993efficient;textual}{semiBRM}. The link function is
#' estimated by a leave-one-out Gaussian Nadaraya-Watson kernel, and the
#' slope ratios are estimated by Klein-Spady quasi-maximum likelihood.
#'
#' @details
#' The package is aimed at the same workflow as
#' \code{\link[stats]{glm}(..., family = binomial())}: a formula interface,
#' \code{coef}, \code{vcov}, \code{predict}, \code{confint}, and marginal
#' effects. The intercept is not identified and is omitted. One continuous
#' regressor is normalized to \eqn{\pm 1}; the remaining coefficients are
#' ratios to that regressor.
#'
#' Default bandwidths follow an adjusted Silverman rule. Coefficient
#' estimation uses \eqn{h = 1.06 \sigma(v) n^{-r}} with \eqn{r = 1/6.01}.
#' Fitted probabilities, prediction, marginal effects, and the asymptotic
#' variance use the usual \eqn{n^{-1/5}} rule of thumb.
#'
#' Computation is done in C++ through \pkg{Rcpp}, with optional \pkg{OpenMP}
#' multithreading. The thread count is chosen when the package is loaded and
#' respects \code{OMP_THREAD_LIMIT} and \code{_R_CHECK_LIMIT_CORES_}.
#'
#' @references
#' \insertAllCited{}
#'
#' @author Hyungil Kye \email{henrykye301@@gmail.com}
#'
#' @useDynLib semiBRM, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Rdpack reprompt
#' @importFrom maxLik maxLik
#' @importFrom generics tidy glance augment
#' @import stats
#' @import parallel
#' @import graphics
#' @name semiBRM-package
#' @aliases semiBRM-package
"_PACKAGE"
