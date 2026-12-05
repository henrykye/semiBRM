#' Tidy a semiBRM fit
#'
#' @param x a fitted \code{semiBRM} object.
#' @param conf.int if \code{TRUE}, add Wald confidence limits.
#' @param conf.level confidence level used when \code{conf.int = TRUE}.
#' @param type variance estimator. See \code{\link{vcov.semiBRM}}.
#' @param newdata optional data for \code{augment}.
#' @param se_fit if \code{TRUE}, add \code{.se.fit} to augmented data.
#' @param ... unused.
#' @return A data frame.
#' @name semiBRM-tidy
#' @examples
#' set.seed(1)
#' n <- 60
#' d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#' d$y <- as.integer(d$x1 - 0.4 * d$x2 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 8))
#' if (requireNamespace("broom", quietly = TRUE)) {
#'   broom::tidy(fit, conf.int = TRUE)
#'   broom::glance(fit)
#'   head(broom::augment(fit))
#' }
#' @export
tidy.semiBRM <- function(x, conf.int = FALSE, conf.level = 0.95,
                         type = c("asymptotic", "hessian", "sandwich"), ...) {
  type <- match.arg(type)
  sm <- summary(x, type = type)
  cf <- sm$coefficients
  out <- data.frame(
    term = rownames(cf),
    estimate = cf[, "Estimate"],
    std.error = cf[, "Std. Error"],
    statistic = cf[, "z value"],
    p.value = cf[, "Pr(>|z|)"],
    row.names = NULL
  )
  if (isTRUE(conf.int)) {
    ci <- confint(x, level = conf.level, type = type)
    out$conf.low <- ci[, 1L]
    out$conf.high <- ci[, 2L]
  }
  out
}

#' @rdname semiBRM-tidy
#' @export
glance.semiBRM <- function(x, ...) {
  ll <- logLik(x)
  data.frame(
    logLik = as.numeric(ll),
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    nobs = nobs(x),
    df = attr(ll, "df"),
    df.residual = x$df.residual,
    n.trim = sum(x$trimming.indicator),
    tau = x$trimming.level
  )
}

#' @rdname semiBRM-tidy
#' @export
augment.semiBRM <- function(x, newdata = NULL, se_fit = FALSE, ...) {
  if (is.null(newdata)) {
    base <- model.frame(x)
    # model.frame may be shorter than napredict-ed residuals; keep the
    # estimation-sample columns stored on the fit.
    out <- data.frame(
      .fitted = as.numeric(x$fitted.values),
      .resid = as.numeric(x$y - x$fitted.values),
      .index = as.numeric(x$linear.predictors)
    )
    if (!is.null(x$y)) out$y <- x$y
    if (se_fit) out$.se.fit <- predict(x, se.fit = TRUE)$se.fit
    extra <- base
    extra <- extra[, setdiff(names(extra), names(out)), drop = FALSE]
    if (ncol(extra) && nrow(extra) == nrow(out)) out <- cbind(extra, out)
    return(out)
  }
  pred <- predict(x, newdata = newdata, se.fit = se_fit)
  if (se_fit) {
    newdata$.fitted <- pred$fit
    newdata$.se.fit <- pred$se.fit
  } else {
    newdata$.fitted <- pred
  }
  newdata
}

#' @keywords internal
#' @exportS3Method marginaleffects::get_coef
get_coef.semiBRM <- function(model, ...) {
  coef(model)
}

#' @keywords internal
#' @exportS3Method marginaleffects::set_coef
set_coef.semiBRM <- function(model, coefs, ...) {
  beta <- coef(model)
  if (!is.null(names(coefs)) && !is.null(names(beta)) &&
      all(names(coefs) %in% names(beta))) {
    beta[names(coefs)] <- as.numeric(coefs)
  } else if (length(coefs) == length(beta)) {
    beta[] <- as.numeric(coefs)
    if (!is.null(names(coefs))) names(beta) <- names(coefs)
  } else {
    stop("Replacement coefficients do not match this semiBRM fit.", call. = FALSE)
  }
  model$coefficients <- beta
  if (length(model$free.index)) {
    model$estimate <- beta[model$free.index]
  }
  model$linear.predictors <- as.vector(model$x %*% beta)
  model$fitted.values <- NULL
  model
}

#' @keywords internal
#' @exportS3Method marginaleffects::get_vcov
get_vcov.semiBRM <- function(model, vcov = NULL, ...) {
  if (is.null(vcov) || isTRUE(vcov) || identical(vcov, "asymptotic")) {
    return(vcov(model, type = "asymptotic"))
  }
  if (is.character(vcov) && length(vcov) == 1L) {
    return(vcov(model, type = vcov))
  }
  if (is.matrix(vcov)) return(vcov)
  vcov(model)
}

#' @keywords internal
#' @exportS3Method insight::get_data
get_data.semiBRM <- function(x, ...) {
  as.data.frame(model.frame(x))
}

#' @keywords internal
#' @exportS3Method marginaleffects::get_predict
get_predict.semiBRM <- function(model, newdata, type = "response", ...) {
  # marginaleffects sometimes passes type = "invlink(link)" or a function.
  if (is.character(type) && length(type) == 1L && type %in% c("link", "response")) {
    pred_type <- type
  } else {
    pred_type <- "response"
  }
  pred <- predict(model, newdata = newdata, type = pred_type, se.fit = FALSE)
  out <- data.frame(estimate = as.numeric(pred))
  # marginaleffects 1.0 keeps rowid only when newdata already has that column.
  if (is.data.frame(newdata) && "rowid" %in% names(newdata) &&
      nrow(newdata) == nrow(out)) {
    out$rowid <- newdata$rowid
  }
  out
}
