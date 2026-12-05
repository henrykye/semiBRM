#' Confidence intervals
#'
#' Wald intervals from \code{\link{vcov.semiBRM}}. The normalized coefficient
#' is not estimated, so its interval is \code{NA}.
#'
#' @param object a fitted \code{semiBRM} object.
#' @param parm optional coefficient names or positions.
#' @param level confidence level.
#' @param type variance estimator. See \code{\link{vcov.semiBRM}}.
#' @param ... unused.
#' @return A numeric matrix with columns for the lower and upper bounds.
#' @export
confint.semiBRM <- function(object, parm, level = 0.95,
                            type = c("asymptotic", "hessian", "sandwich"),
                            ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  type <- match.arg(type)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("`level` must lie strictly between 0 and 1.", call. = FALSE)
  }
  cf <- coef(object)
  se <- sqrt(diag(vcov(object, type = type)))
  se[object$anchor.index] <- NA_real_
  a <- (1 - level) / 2
  fac <- stats::qnorm(c(a, 1 - a))
  ci <- cbind(cf + fac[1L] * se, cf + fac[2L] * se)
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 7), "%")
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' Log-likelihood
#'
#' The value is the trimmed quasi-log-likelihood at the estimate. \code{df}
#' counts free slope ratios only. The anchor coefficient is not counted
#' because it is normalized, and the nonparametric link is profiled out.
#'
#' @param object a fitted \code{semiBRM} object.
#' @param ... unused.
#' @return An object of class \code{logLik}.
#' @export
logLik.semiBRM <- function(object, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  val <- object$log.likelihood
  attr(val, "nobs") <- nobs(object)
  attr(val, "df") <- object$rank
  class(val) <- "logLik"
  val
}

#' Number of observations
#'
#' @param object a fitted \code{semiBRM} object.
#' @param ... unused.
#' @return The number of observations used after omitting missing values.
#' @export
nobs.semiBRM <- function(object, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  if (!is.null(object$nobs)) object$nobs else length(object$y)
}

#' Residuals
#'
#' @param object a fitted \code{semiBRM} object.
#' @param type \code{"response"} for \eqn{y - \hat p}, \code{"pearson"} for
#'   Pearson residuals, or \code{"deviance"} for binomial deviance residuals.
#' @param ... unused.
#' @return A numeric vector.
#' @export
residuals.semiBRM <- function(object, type = c("response", "deviance", "pearson"), ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  type <- match.arg(type)
  y <- object$y
  mu <- object$fitted.values
  if (is.null(mu)) mu <- as.numeric(fitted(object))
  mu_c <- pmin(pmax(mu, 1e-12), 1 - 1e-12)
  r <- switch(
    type,
    response = y - mu,
    pearson = (y - mu_c) / sqrt(mu_c * (1 - mu_c)),
    deviance = {
      dev <- ifelse(y == 1, -2 * log(mu_c), -2 * log(1 - mu_c))
      sign(y - mu_c) * sqrt(pmax(dev, 0))
    }
  )
  stats::naresid(object$na.action, r)
}

#' Formula, terms, model frame, and model matrix
#'
#' @param x,formula,object a fitted \code{semiBRM} object.
#' @param formula. an updated formula, passed to \code{\link[stats]{update.formula}}.
#' @param evaluate if \code{TRUE}, refit the updated call.
#' @param ... further updates.
#' @name semiBRM-model-frame
#' @return The requested model component.
#' @export
formula.semiBRM <- function(x, ...) {
  if (!is.null(x$formula)) return(x$formula)
  cn <- names(coef(x))
  stats::as.formula(paste("y ~", paste(cn, collapse = " + "), "- 1"))
}

#' @rdname semiBRM-model-frame
#' @export
terms.semiBRM <- function(x, ...) {
  if (is.null(x$terms)) {
    stop("Terms are stored for formula fits.", call. = FALSE)
  }
  x$terms
}

#' @rdname semiBRM-model-frame
#' @export
model.frame.semiBRM <- function(formula, ...) {
  if (!is.null(formula$model)) return(formula$model)
  data.frame(y = formula$y, formula$x, check.names = FALSE)
}

#' @rdname semiBRM-model-frame
#' @export
model.matrix.semiBRM <- function(object, ...) {
  object$x
}

#' @rdname semiBRM-model-frame
#' @export
na.action.semiBRM <- function(object, ...) {
  object$na.action
}

#' @rdname semiBRM-model-frame
#' @export
update.semiBRM <- function(object, formula., ..., evaluate = TRUE) {
  if (is.null(object$call)) stop("The fit has no call to update.", call. = FALSE)
  call <- object$call
  if (!missing(formula.)) {
    if (is.null(object$formula)) {
      stop("`update()` with a new formula requires a formula fit.", call. = FALSE)
    }
    call$formula <- stats::update(stats::as.formula(object$formula), formula.)
  }
  extras <- match.call(expand.dots = FALSE)$`...`
  if (length(extras)) {
    for (nm in names(extras)) call[[nm]] <- extras[[nm]]
  }
  if (evaluate) eval(call, parent.frame()) else call
}

#' Plot the estimated link against probit and logit
#'
#' Draws the Gaussian Nadaraya-Watson estimate of \eqn{P(Y = 1 \mid v)} and
#' overlays probit and logit curves fitted to the same index.
#'
#' @param x a fitted \code{semiBRM} object.
#' @param main,xlab,ylab title and axis labels.
#' @param ... further arguments passed to \code{\link[graphics]{plot}}.
#' @return \code{NULL}, invisibly.
#' @export
#' @examples
#' set.seed(1)
#' n <- 80
#' x1 <- rnorm(n)
#' y <- as.integer(x1 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
#' plot(fit)
plot.semiBRM <- function(x, main = "Estimated link",
                         xlab = "Index", ylab = "P(Y = 1 | index)", ...) {
  if (!inherits(x, "semiBRM")) stop("`x` must be a semiBRM fit.", call. = FALSE)
  v <- as.vector(x$x %*% coef(x))
  y <- x$y
  h <- .rot_h(v, 1/5)
  lo <- stats::quantile(v, x$trimming.level, names = FALSE)
  hi <- stats::quantile(v, 1 - x$trimming.level, names = FALSE)
  grid <- seq(lo, hi, length.out = 80)
  G <- GaussianNadarayaWatsonEstimator(v, y, h, grid)
  pr <- suppressWarnings(stats::glm(y ~ v, family = stats::binomial("probit")))
  lg <- suppressWarnings(stats::glm(y ~ v, family = stats::binomial("logit")))
  nd <- data.frame(v = grid)
  ylim <- range(c(G, 0, 1), finite = TRUE)
  graphics::plot(grid, G, type = "l", lwd = 2, ylim = ylim,
                 main = main, xlab = xlab, ylab = ylab, ...)
  graphics::lines(grid, stats::predict(pr, newdata = nd, type = "response"),
                  col = "firebrick", lty = 2, lwd = 1.5)
  graphics::lines(grid, stats::predict(lg, newdata = nd, type = "response"),
                  col = "steelblue", lty = 3, lwd = 1.5)
  graphics::legend(
    "topleft",
    legend = c("semiBRM", "Probit", "Logit"),
    col = c("black", "firebrick", "steelblue"),
    lty = c(1, 2, 3), lwd = c(2, 1.5, 1.5), bty = "n"
  )
  invisible(NULL)
}
