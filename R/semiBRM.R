#' Semiparametric binary response model
#'
#' Quasi-maximum likelihood for the Klein and Spady (1993) single-index
#' binary response model. The intercept is omitted. One continuous
#' regressor, selected by \code{normalize}, is fixed at \eqn{\pm 1}
#' (\code{sign}); the remaining coefficients are ratios to that regressor.
#'
#' @param x a numeric design matrix, or a formula.
#' @param y a binary response: 0/1 numeric, logical, or a two-level factor.
#'   For a factor, the second level is the success class, as in
#'   \code{\link[stats]{glm}}.
#' @param formula a model formula. The intercept is dropped.
#' @param data a data frame containing the variables in \code{formula}.
#' @param subset an optional expression selecting rows of \code{data}.
#' @param na.action a function that handles missing values. The default is
#'   \code{\link[stats]{na.omit}}.
#' @param r positive exponent in the estimation bandwidth
#'   \eqn{h = 1.06 \sigma(v) n^{-r}}. The default \code{1/6.01} is the
#'   Silverman exponent used for \eqn{\sqrt{n}}-consistent slope ratios.
#' @param tau trimming level passed to \code{\link{TrimmingIndicator}}. The
#'   pilot step trims on the continuous columns of \code{x}; the primary step
#'   trims on the pilot index. The default \code{0.025} keeps the central
#'   95 percent of that index.
#' @param normalize column index or name of the continuous regressor whose
#'   coefficient is normalized. The default is the first column.
#' @param sign normalization sign. \code{"auto"} matches the sign of a probit
#'   pilot so the index points the same way as the probit fit. \code{"positive"}
#'   and \code{1} fix the anchor coefficient at \eqn{+1}; \code{"negative"} and
#'   \eqn{-1} fix it at \eqn{-1}.
#' @param ... further arguments passed to \code{\link[maxLik]{maxLik}},
#'   including \code{control}.
#'
#' @return An object of class \code{semiBRM}. \code{coef()} returns the full
#'   coefficient vector, including the normalized anchor.
#'   \code{estimate} stores the free coefficients only.
#'
#' @details
#' Estimation is two-step, as in Klein and Spady (1993). A pilot fit is
#' trimmed on the raw continuous covariates. The primary fit is trimmed on
#' the pilot index and is maximized by BFGS with an analytical score. The
#' bandwidth is recomputed from the current index at every trial value, and
#' the score accounts for that dependence.
#'
#' The anchor regressor must be continuous. Binary and factor columns are
#' legal as free regressors, but not as the normalizing variable.
#'
#' @seealso [MarginalEffects], [BandwidthGridSearch], [vcov.semiBRM]
#' @references
#' \insertCite{klein1993efficient}{semiBRM}
#'
#' \insertAllCited{}
#'
#' @examples
#' set.seed(1)
#' n <- 80
#' d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#' # Heteroskedastic errors, so a probit or logit link is misspecified.
#' d$y <- as.integer(d$x1 - 0.5 * d$x2 + rnorm(n) * (0.4 + abs(d$x1)) > 0)
#' fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 12))
#' coef(fit)
#' b <- coef(glm(y ~ x1 + x2, family = binomial(link = "probit"), data = d))
#' c(x1 = 1, x2 = unname(b["x2"] / b["x1"]))
#' head(predict(fit))
#'
#' @export
semiBRM <- function(x, ...) {
  UseMethod("semiBRM")
}

#' @rdname semiBRM
#' @export
semiBRM.default <- function(x, y, r = 1/6.01, tau = 0.025,
                            normalize = 1L,
                            sign = "auto", ...) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.numeric(x) && is.null(dim(x))) x <- matrix(x, ncol = 1L)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("`x` must be a numeric matrix or vector.", call. = FALSE)
  }
  storage.mode(x) <- "double"
  if ("(Intercept)" %in% colnames(x)) {
    x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  }
  yc <- .coerce_y(y)
  y <- yc$y
  if (nrow(x) != length(y)) stop("`x` and `y` have different lengths.", call. = FALSE)
  if (anyNA(x)) {
    stop("`x` contains missing values. Use the formula method with `na.action`.", call. = FALSE)
  }
  if (!is.finite(r) || r <= 0) stop("`r` must be a positive number.", call. = FALSE)
  if (!is.finite(tau) || tau <= 0 || tau >= 0.5) {
    stop("`tau` must lie strictly between 0 and 0.5.", call. = FALSE)
  }
  n <- length(y)
  if (n < 8L) stop("semiBRM needs at least 8 complete observations.", call. = FALSE)
  if (length(unique(y)) < 2L) stop("The response has no variation.", call. = FALSE)

  resolved <- .resolve_anchor(normalize, x)
  X <- resolved$X
  anchor <- resolved$index
  cn <- colnames(X)
  k <- ncol(X)
  if (length(unique(X[, anchor])) <= 2L || !is.finite(stats::sd(X[, anchor])) ||
      stats::sd(X[, anchor]) <= 1e-8) {
    stop(
      "The normalizing regressor '", cn[anchor],
      "' must be continuous with non-trivial variation. Set `normalize` to another column.",
      call. = FALSE
    )
  }
  pilot <- .pilot_coefficients(X, y)
  anchor_sign <- .resolve_anchor_sign(sign, pilot[anchor])
  free <- seq_len(k)[-anchor]
  p <- length(free)
  free_names <- cn[free]

  if (is.finite(pilot[anchor]) && abs(pilot[anchor]) >= 1e-8) {
    theta0 <- as.numeric(pilot[free] * (anchor_sign / pilot[anchor]))
  } else {
    theta0 <- rep(0, p)
  }
  theta0[!is.finite(theta0)] <- 0
  theta0 <- pmin(pmax(theta0, -8), 8)
  names(theta0) <- free_names

  cache <- new.env(parent = emptyenv())
  trimming_indicator <- rep(1L, n)

  evaluate <- function(theta) {
    theta <- as.numeric(theta)
    beta_now <- .beta_from_theta(theta, k, anchor, anchor_sign, cn)
    key <- paste(
      c(sprintf("%.14g", beta_now), sprintf("%.14g", sum(trimming_indicator * seq_len(n)))),
      collapse = "|"
    )
    if (identical(cache$key, key)) return(cache$val)
    v <- as.vector(X %*% beta_now)
    h <- tryCatch(.rot_h(v, r), error = function(e) NA_real_)
    if (!is.finite(h) || h <= 0) {
      val <- list(
        loglik = -1e12,
        gradient = rep(0, p),
        score = matrix(0, n, p),
        prob = rep(NA_real_, n)
      )
    } else {
      Z <- .free_Z(X, free)
      val <- .ks_loglik_grad(y, v, Z, h, trimming_indicator, get_num_threads())
    }
    cache$key <- key
    cache$val <- val
    val
  }
  loglik_fun <- function(theta) {
    ll <- evaluate(theta)$loglik
    if (!is.finite(ll)) -1e12 else ll
  }
  grad_fun <- function(theta) {
    g <- as.numeric(evaluate(theta)$gradient)
    if (length(g) != p || any(!is.finite(g))) g <- rep(0, p)
    names(g) <- free_names
    g
  }

  if (p == 0L) {
    trimming_indicator <- TrimmingIndicator(as.vector(X[, anchor] * anchor_sign), tau)
    ev <- evaluate(numeric(0))
    qmle <- list(
      estimate = numeric(0),
      maximum = ev$loglik,
      gradient = numeric(0),
      hessian = matrix(numeric(0), 0L, 0L),
      code = 0L,
      message = "No free parameters; the index is fully normalized.",
      iterations = 0L,
      control = list()
    )
  } else {
    trimming_indicator <- .pilot_trim(X, tau)
    qmle0 <- maxLik::maxLik(
      logLik = loglik_fun, grad = grad_fun, start = theta0,
      method = "BFGS", ...
    )
    beta_pilot <- .beta_from_theta(qmle0$estimate, k, anchor, anchor_sign, cn)
    trimming_indicator <- TrimmingIndicator(as.vector(X %*% beta_pilot), tau)
    if (sum(trimming_indicator) < p + 2L) {
      warning(
        "Index trimming retained too few observations; the primary fit uses the full sample.",
        call. = FALSE
      )
      trimming_indicator <- rep(1L, n)
    }
    qmle <- maxLik::maxLik(
      logLik = loglik_fun, grad = grad_fun, start = qmle0$estimate,
      method = "BFGS", ...
    )
  }

  beta <- .beta_from_theta(qmle$estimate, k, anchor, anchor_sign, cn)
  H <- qmle$hessian
  if (p > 0L && (is.null(H) || !is.matrix(H) || any(!is.finite(H)) ||
                 !all(dim(H) == c(p, p)))) {
    eps <- 1e-5
    H <- matrix(0, p, p)
    th <- as.numeric(qmle$estimate)
    for (j in seq_len(p)) {
      ej <- rep(0, p)
      ej[j] <- eps
      H[, j] <- (grad_fun(th + ej) - grad_fun(th - ej)) / (2 * eps)
    }
  }
  if (p > 0L) {
    H <- (H + t(H)) / 2
    dimnames(H) <- list(free_names, free_names)
  }
  v <- as.vector(X %*% beta)
  h_fit <- .rot_h(v, 1/5)
  fitted_values <- GaussianNadarayaWatsonEstimator(v, y, h_fit)
  iterations <- qmle$iterations
  if (length(iterations) != 1L) iterations <- sum(iterations)

  structure(
    list(
      coefficients = beta,
      estimate = beta[free],
      anchor = cn[anchor],
      anchor.index = anchor,
      anchor.sign = anchor_sign,
      normalize = if (is.character(normalize)) normalize else cn[anchor],
      free.index = free,
      log.likelihood = unname(qmle$maximum),
      gradient = {
        g <- as.numeric(qmle$gradient)
        if (length(g) == p) names(g) <- free_names
        g
      },
      hessian = H,
      code = qmle$code,
      message = qmle$message,
      iter = as.integer(iterations),
      control = qmle$control,
      x = X,
      y = y,
      y.levels = yc$levels,
      fitted.values = fitted_values,
      linear.predictors = v,
      residuals = y - fitted_values,
      r = r,
      trimming.level = tau,
      trimming.indicator = trimming_indicator,
      nobs = n,
      df.residual = n - p,
      rank = p,
      na.action = NULL,
      contrasts = attr(x, "contrasts"),
      call = match.call()
    ),
    class = "semiBRM"
  )
}

#' @rdname semiBRM
#' @export
semiBRM.formula <- function(formula, data, subset, na.action = na.omit,
                            r = 1/6.01, tau = 0.025,
                            normalize = 1L, sign = "auto", ...) {
  cl <- match.call()
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "na.action"), names(mf), 0L)
  mf <- mf[c(1L, m)]
  mf$drop.unused.levels <- TRUE
  mf$na.action <- na.action
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())
  mt <- attr(mf, "terms")
  attr(mt, "intercept") <- 0L
  attr(mf, "terms") <- mt
  y <- stats::model.response(mf)
  X <- stats::model.matrix(mt, mf)
  est <- semiBRM.default(
    x = X, y = y, r = r, tau = tau,
    normalize = normalize, sign = sign, ...
  )
  est$call <- cl
  est$formula <- formula
  est$terms <- mt
  est$xlevels <- .xlevels_from_frame(mt, mf)
  est$contrasts <- attr(X, "contrasts")
  est$na.action <- attr(mf, "na.action")
  est$model <- mf
  est
}

#' Coefficients
#'
#' The normalized anchor coefficient is included and equals \eqn{\pm 1}.
#'
#' @param object a fitted \code{semiBRM} object.
#' @param ... unused.
#' @return A named numeric vector.
#' @export
coef.semiBRM <- function(object, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  object$coefficients
}

#' Fitted probabilities
#'
#' Leave-one-out Nadaraya-Watson estimates of \eqn{P(Y=1 \mid x)} on the
#' estimation sample. The default bandwidth is the Silverman rule of thumb
#' with exponent \eqn{1/5}.
#'
#' @param object a fitted \code{semiBRM} object.
#' @param h optional positive bandwidth, or \code{"cv"} to use
#'   \code{\link{select_bandwidth}}. The default is the stored fit, which
#'   uses the Silverman \eqn{n^{-1/5}} rule.
#' @param ... unused.
#' @return A numeric vector. With \code{na.exclude}, omitted rows are restored.
#' @export
fitted.semiBRM <- function(object, h = NULL, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  if (is.null(h) && !is.null(object$fitted.values)) {
    fv <- object$fitted.values
  } else {
    v <- as.vector(object$x %*% coef(object))
    h <- .resolve_link_h(object, h, v)
    fv <- GaussianNadarayaWatsonEstimator(v, object$y, h)
  }
  stats::napredict(object$na.action, fv)
}

#' Predict conditional probabilities or the index
#'
#' @param object a fitted \code{semiBRM} object.
#' @param newdata an optional data frame or matrix. Omitted rows of the
#'   original fit are not rebuilt; pass the estimation design to
#'   \code{newdata} to score those rows again.
#' @param type \code{"response"} for \eqn{P(Y=1 \mid x)} or \code{"link"} for
#'   the single index \eqn{x'\hat\beta}.
#' @param se.fit if \code{TRUE}, return a list with \code{fit}, \code{se.fit},
#'   and \code{in.support}. With \code{se = "analytic"} (the default),
#'   response standard errors add the kernel variance of the Nadaraya-Watson
#'   regression to the delta-method variance from \code{\link{vcov.semiBRM}}.
#'   Link standard errors are the delta-method standard errors of the index.
#'   The normalized coefficient has variance 0. \code{se = "bootstrap"}
#'   replaces those standard errors with the pairs bootstrap used by
#'   \code{vcov(..., type = "bootstrap")}. The bootstrap spread is not added
#'   to the analytic kernel variance.
#' @param h optional bandwidth for \code{type = "response"}, or \code{"cv"}
#'   for \code{\link{select_bandwidth}}. \code{se} is used only when
#'   \code{se.fit = TRUE}.
#' @param se \code{"analytic"} or \code{"bootstrap"}. Used only when
#'   \code{se.fit = TRUE}.
#' @param nboot number of bootstrap replications when \code{se = "bootstrap"}.
#' @param ... unused. A defunct \code{boot.se} argument produces a warning.
#' @return A numeric vector, or a list when \code{se.fit = TRUE}.
#' @export
#' @examples
#' set.seed(1)
#' n <- 60
#' d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#' d$y <- as.integer(d$x1 - 0.5 * d$x2 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1 + x2, data = d, control = list(iterlim = 8))
#' head(predict(fit))
#' head(predict(fit, type = "link"))
#' predict(fit, newdata = d[1:2, ], se.fit = TRUE)
predict.semiBRM <- function(object, newdata = NULL,
                            type = c("response", "link"),
                            se.fit = FALSE, h = NULL,
                            se = c("analytic", "bootstrap"),
                            nboot = 50L, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  type <- match.arg(type)
  dots <- list(...)
  if (!is.null(dots$boot.se)) {
    warning(
      "`boot.se` is defunct. Use `se.fit = TRUE` for standard errors.",
      call. = FALSE
    )
  }
  se_type <- if (isTRUE(se.fit)) match.arg(se) else NA_character_
  beta <- coef(object)
  X <- .design_from_newdata(object, newdata)
  ok <- stats::complete.cases(X)
  v_train <- as.vector(object$x %*% beta)
  h <- .resolve_link_h(object, h, v_train)
  n <- length(object$y)
  V <- if (identical(se_type, "analytic")) vcov(object, type = "asymptotic") else NULL

  link <- rep(NA_real_, nrow(X))
  if (any(ok)) link[ok] <- as.vector(X[ok, , drop = FALSE] %*% beta)

  in_support <- rep(FALSE, nrow(X))
  bounds <- stats::quantile(v_train, c(object$trimming.level, 1 - object$trimming.level), names = FALSE)
  in_support[ok] <- link[ok] > bounds[1L] & link[ok] < bounds[2L]

  if (type == "link") {
    fit <- link
    se <- NULL
    if (identical(se_type, "analytic")) {
      se <- rep(NA_real_, nrow(X))
      if (any(ok)) {
        XV <- X[ok, , drop = FALSE] %*% V
        se[ok] <- sqrt(pmax(rowSums(XV * X[ok, , drop = FALSE]), 0))
      }
    }
  } else {
    fit <- rep(NA_real_, nrow(X))
    se <- if (isTRUE(se.fit)) rep(NA_real_, nrow(X)) else NULL
    if (any(ok)) {
      if (is.null(newdata)) {
        ev <- .ks_link_stats(object$y, v_train, .free_Z(object$x, object$free.index), h, get_num_threads())
        prob <- ev$G
        deriv <- ev$g
        dens <- ev$density
        # In-sample predictions follow the original row order.
        if (nrow(X) == n && isTRUE(all.equal(X, object$x, check.attributes = FALSE))) {
          fit <- prob
        } else {
          scored <- .nw_gaussian_eval(object$y, v_train, link[ok], h, get_num_threads())
          fit[ok] <- scored$prob
          deriv <- scored$deriv
          dens <- scored$density
        }
      } else {
        scored <- .nw_gaussian_eval(object$y, v_train, link[ok], h, get_num_threads())
        fit[ok] <- scored$prob
        deriv <- scored$deriv
        dens <- scored$density
      }
      fit <- pmin(pmax(fit, 0), 1)
      if (identical(se_type, "analytic")) {
        int_k2 <- 1 / (2 * sqrt(pi))
        if (is.null(newdata) && length(deriv) == n && length(fit) == n) {
          g <- deriv
          f <- dens
          XX <- object$x
          pp <- pmin(pmax(fit, 1e-8), 1 - 1e-8)
          se2_k <- pp * (1 - pp) * int_k2 / (n * h * pmax(f, 1e-12))
          gX <- XX * g
          se2_p <- rowSums((gX %*% V) * gX)
          se <- sqrt(pmax(se2_k + se2_p, 0))
        } else {
          g <- deriv
          f <- dens
          pp <- pmin(pmax(fit[ok], 1e-8), 1 - 1e-8)
          se2_k <- pp * (1 - pp) * int_k2 / (n * h * pmax(f, 1e-12))
          gX <- X[ok, , drop = FALSE] * g
          se2_p <- rowSums((gX %*% V) * gX)
          se[ok] <- sqrt(pmax(se2_k + se2_p, 0))
        }
      }
    }
  }

  if (identical(se_type, "bootstrap")) {
    se <- .bootstrap_prediction_se(object, X, type, h, nboot)
  }

  if (!is.null(newdata)) {
    fit <- .pad_na_predictions(X, fit)
    if (isTRUE(se.fit)) se <- .pad_na_predictions(X, se)
  } else {
    fit <- stats::napredict(object$na.action, fit)
    if (isTRUE(se.fit)) {
      se <- stats::napredict(object$na.action, se)
      in_support <- stats::napredict(object$na.action, as.numeric(in_support))
      in_support <- !is.na(in_support) & in_support > 0.5
    }
  }

  if (!isTRUE(se.fit)) return(fit)
  list(fit = fit, se.fit = se, in.support = as.logical(in_support))
}

#' Variance-covariance matrix
#'
#' @param object a fitted \code{semiBRM} object.
#' @param type \code{"asymptotic"} is the Klein-Spady conditional-centered
#'   information matrix. \code{"hessian"} is the inverse observed Hessian of
#'   the trimmed quasi-log-likelihood. \code{"sandwich"} is the Hessian
#'   outer-product sandwich of that quasi-likelihood. \code{"bootstrap"}
#'   refits the model on resampled rows. The anchor row and column are zero
#'   because that coefficient is normalized.
#' @param nboot number of bootstrap replications when \code{type = "bootstrap"}.
#' @param ... unused.
#' @return A square matrix aligned with \code{coef(object)}.
#' @export
#' @examples
#' set.seed(1)
#' n <- 70
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' y <- as.integer(x1 - 0.4 * x2 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1 + x2, control = list(iterlim = 12))
#' vcov(fit)[2, 2]
vcov.semiBRM <- function(object,
                         type = c("asymptotic", "hessian", "sandwich", "bootstrap"),
                         nboot = 50L, ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  type <- match.arg(type)
  free <- object$free.index
  if (type == "bootstrap") return(.vcov_bootstrap(object, nboot))
  if (!length(free)) return(.full_vcov(object, matrix(0, 0, 0)))
  if (type == "asymptotic") {
    comp <- .ks_components(object)
    return(.full_vcov(object, comp$V))
  }
  H <- object$hessian
  if (is.null(H) || any(!is.finite(H))) {
    stop("The observed Hessian is unavailable. Use type = \"asymptotic\".", call. = FALSE)
  }
  if (type == "hessian") {
    return(.full_vcov(object, .invert_sym(-H)))
  }
  sc <- .quasi_scores(object)
  S <- crossprod(sc)
  Hinv <- .invert_sym(H)
  Vsand <- Hinv %*% S %*% Hinv
  Vsand <- (Vsand + t(Vsand)) / 2
  .full_vcov(object, Vsand)
}

.bootstrap_refits <- function(object, nboot) {
  nboot <- suppressWarnings(as.integer(nboot)[1L])
  if (!is.finite(nboot) || nboot < 2L) {
    stop("`nboot` must be an integer of at least 2.", call. = FALSE)
  }
  X <- object$x
  y <- object$y
  n <- nrow(X)
  # maxLik returns an S4 MaxControl object; pass a plain list back in.
  iterlim <- 25L
  ctrl0 <- object$control
  raw_iter <- if (isS4(ctrl0)) {
    tryCatch(ctrl0@iterlim, error = function(e) NULL)
  } else if (is.list(ctrl0)) {
    ctrl0$iterlim
  } else {
    NULL
  }
  if (is.numeric(raw_iter) && length(raw_iter) == 1L && is.finite(raw_iter)) {
    iterlim <- min(25L, as.integer(raw_iter))
  }
  ctrl <- list(iterlim = max(1L, iterlim))
  fits <- vector("list", nboot)
  for (b in seq_len(nboot)) {
    ii <- sample.int(n, n, replace = TRUE)
    fits[[b]] <- tryCatch(
      semiBRM.default(
        X[ii, , drop = FALSE], y[ii],
        r = object$r, tau = object$trimming.level,
        normalize = object$anchor.index, sign = object$anchor.sign,
        control = ctrl
      ),
      error = function(e) NULL
    )
  }
  fits <- fits[!vapply(fits, is.null, logical(1L))]
  if (length(fits) < 2L) {
    stop("Bootstrap failed: fewer than two replications converged.", call. = FALSE)
  }
  fits
}

.bootstrap_prediction_se <- function(object, X, type, h, nboot) {
  fits <- .bootstrap_refits(object, nboot)
  n <- nrow(X)
  ok <- stats::complete.cases(X)
  P <- matrix(NA_real_, length(fits), n)
  for (b in seq_along(fits)) {
    beta_b <- coef(fits[[b]])
    link_b <- rep(NA_real_, n)
    if (any(ok)) link_b[ok] <- as.vector(X[ok, , drop = FALSE] %*% beta_b)
    if (type == "link") {
      P[b, ] <- link_b
    } else if (any(ok)) {
      v_b <- as.vector(fits[[b]]$x %*% beta_b)
      P[b, ok] <- GaussianNadarayaWatsonEstimator(
        v_b, fits[[b]]$y, h, args = link_b[ok]
      )
    }
  }
  apply(P, 2L, .boot_sd)
}

.vcov_bootstrap <- function(object, nboot) {
  fits <- .bootstrap_refits(object, nboot)
  draws <- do.call(rbind, lapply(fits, coef))
  ok <- stats::complete.cases(draws)
  if (sum(ok) < 2L) {
    stop("Bootstrap failed: fewer than two replications converged.", call. = FALSE)
  }
  cn <- names(coef(object))
  V <- stats::cov(draws[ok, , drop = FALSE])
  dimnames(V) <- list(cn, cn)
  # The anchor is held fixed inside every replication.
  V[object$anchor.index, ] <- 0
  V[, object$anchor.index] <- 0
  V
}

#' @export
print.semiBRM <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Semiparametric binary response model (Klein-Spady QMLE)\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  cat("Coefficients:\n")
  print.default(format(coef(x), digits = digits), print.gap = 2L, quote = FALSE)
  cat(sprintf(
    "\nLog-likelihood: %s   n: %d   free parameters: %d\n",
    format(x$log.likelihood, digits = digits), nobs(x), x$rank
  ))
  if (!is.null(x$y.levels)) {
    cat(sprintf("Success class: %s (baseline %s)\n", x$y.levels[2L], x$y.levels[1L]))
  }
  invisible(x)
}

#' Summary of a semiBRM fit
#'
#' @param object a fitted \code{semiBRM} object.
#' @param type variance estimator passed to \code{\link{vcov.semiBRM}}.
#'   Bootstrap variances are not used here; request those from \code{vcov}.
#' @param ... unused.
#' @return An object of class \code{summary.semiBRM}.
#' @export
summary.semiBRM <- function(object,
                            type = c("asymptotic", "hessian", "sandwich"),
                            ...) {
  if (!inherits(object, "semiBRM")) stop("`object` must be a semiBRM fit.", call. = FALSE)
  type <- match.arg(type)
  beta <- coef(object)
  se <- sqrt(diag(vcov(object, type = type)))
  se[object$anchor.index] <- NA_real_
  z <- beta / se
  pval <- 2 * stats::pnorm(-abs(z))
  tab <- cbind(
    Estimate = beta,
    `Std. Error` = se,
    `z value` = z,
    `Pr(>|z|)` = pval
  )
  tab[object$anchor.index, 2:4] <- NA_real_
  res <- list(
    call = object$call,
    coefficients = tab,
    code = object$code,
    message = object$message,
    iter = object$iter,
    log.likelihood = object$log.likelihood,
    obs = nobs(object),
    rank = object$rank,
    type = type,
    anchor = object$anchor,
    anchor.sign = object$anchor.sign,
    y.levels = object$y.levels,
    r = object$r,
    trimming.level = object$trimming.level
  )
  class(res) <- "summary.semiBRM"
  res
}

#' @export
print.summary.semiBRM <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Semiparametric binary response model (Klein-Spady)\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  cat(sprintf("Variance: %s\n\n", x$type))
  stats::printCoefmat(x$coefficients, digits = digits, P.values = TRUE, has.Pvalue = TRUE, na.print = "")
  cat(sprintf(
    "\nLog-likelihood: %s   n: %d   free parameters: %d\n",
    format(x$log.likelihood, digits = digits), x$obs, x$rank
  ))
  if (!is.null(x$message)) {
    cat(sprintf("Optimizer: %s (code %s, %s iterations)\n", x$message, x$code, x$iter))
  }
  cat(sprintf(
    "Anchor '%s' is normalized to %s. Free coefficients are ratios to that anchor.\n",
    x$anchor, format(x$anchor.sign, digits = digits)
  ))
  if (!is.null(x$y.levels)) {
    cat(sprintf("Success class: %s (baseline %s)\n", x$y.levels[2L], x$y.levels[1L]))
  }
  invisible(x)
}
