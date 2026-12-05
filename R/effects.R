.me_vector <- function(X, y, beta, j, delta, h) {
  v <- as.vector(X %*% beta)
  shift <- delta * beta[j]
  g0 <- GaussianNadarayaWatsonEstimator(v, y, h)
  g1 <- GaussianNadarayaWatsonEstimator(v, y, h, v + shift)
  list(me = g1 - g0, v = v, shift = shift, g0 = g0)
}

.finite_diff_ame <- function(X, y, beta, free, j, delta, h, idx) {
  p <- length(free)
  if (!p || !length(idx)) return(numeric(p))
  eps <- 1e-5
  d <- numeric(p)
  for (k in seq_len(p)) {
    bp <- bm <- beta
    step <- eps * max(1, abs(beta[free[k]]))
    bp[free[k]] <- bp[free[k]] + step
    bm[free[k]] <- bm[free[k]] - step
    mp <- .me_vector(X, y, bp, j, delta, h)$me
    mm <- .me_vector(X, y, bm, j, delta, h)$me
    d[k] <- (mean(mp[idx]) - mean(mm[idx])) / (2 * step)
  }
  d
}

.me_se <- function(me, y, v, G, h, shift, idx, d_ame, V, scores) {
  n <- length(y)
  ng <- length(idx)
  if (!ng) return(NA_real_)
  ame <- mean(me[idx])
  ev0 <- .nw_gaussian_eval(y, v, v, h, get_num_threads())
  evs <- .nw_gaussian_eval(y, v, v - shift, h, get_num_threads())
  f <- ev0$density
  fs <- evs$density
  f_floor <- stats::quantile(f[is.finite(f) & f > 0], 0.05, names = FALSE, type = 7)
  if (!is.finite(f_floor) || f_floor <= 0) f_floor <- 1e-8
  f <- pmax(f, f_floor)
  ratio <- fs / f
  ratio[!is.finite(ratio)] <- 1
  ratio <- pmin(pmax(ratio, 0), 25)
  Guse <- G
  Guse[!is.finite(Guse)] <- 0.5
  psi <- numeric(n)
  psi[idx] <- (n / ng) * ((me[idx] - ame) + (y[idx] - Guse[idx]) * (ratio[idx] - 1))
  if (length(d_ame) && length(V) && ncol(scores)) {
    IF <- scores %*% (n * V)
    psi <- psi + as.numeric(IF %*% d_ame)
  }
  psi[!is.finite(psi)] <- 0
  se <- sqrt(sum(psi^2) / n^2)
  if (!is.finite(se)) {
    se_s <- stats::sd(me[idx]) / sqrt(ng)
    se_p <- if (length(d_ame) && length(V)) sqrt(max(0, drop(d_ame %*% V %*% d_ame))) else 0
    se <- sqrt(se_s^2 + se_p^2)
  }
  se
}

#' Marginal effects
#'
#' Finite-difference effects of one regressor on the semiparametric
#' conditional probability. Standard errors are an influence-function
#' approximation: they combine heterogeneity of the individual effects,
#' kernel uncertainty in the link, and uncertainty in the slope ratios.
#'
#' @param fit a fitted \code{semiBRM} object.
#' @param variable column index or name of the regressor to shift.
#' @param delta size of the shift in the regressor's own units.
#' @param p.cutoffs optional probabilities that split the sample into
#'   quantile groups of \code{variable}. \code{NULL} returns the average effect.
#' @param h optional bandwidth. The default is the Silverman \eqn{n^{-1/5}} rule.
#' @param trimming if \code{TRUE}, average only over index points inside the
#'   fit's trimming quantiles (\code{fit$trimming.level}, not the bandwidth
#'   exponent).
#' @return A named vector with \code{Marg.Eff} and \code{Std.Err}, or a matrix
#'   with one row per quantile group.
#' @export
#' @examples
#' set.seed(1)
#' n <- 70
#' x1 <- rnorm(n)
#' x2 <- rnorm(n)
#' y <- as.integer(x1 - 0.5 * x2 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1 + x2, control = list(iterlim = 12))
#' MarginalEffects(fit, "x1", delta = 0.1, trimming = TRUE)
MarginalEffects <- function(fit, variable, delta, p.cutoffs = NULL,
                            h = NULL, trimming = FALSE) {
  if (!inherits(fit, "semiBRM")) stop("`fit` must be a semiBRM fit.", call. = FALSE)
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta)) {
    stop("`delta` must be a finite number.", call. = FALSE)
  }
  X <- fit$x
  y <- fit$y
  beta <- coef(fit)
  cn <- colnames(X)
  if (is.character(variable)) {
    j <- match(variable, cn)
    if (is.na(j)) stop("Unknown variable '", variable, "'.", call. = FALSE)
  } else if (is.numeric(variable) && length(variable) == 1L) {
    j <- as.integer(round(variable))
    if (is.na(j) || j < 1L || j > ncol(X)) stop("`variable` is out of range.", call. = FALSE)
  } else {
    stop("`variable` must be a column name or index.", call. = FALSE)
  }
  if (length(unique(X[, j])) <= 2L) {
    warning(
      "Finite-difference effects are most meaningful for continuous regressors.",
      call. = FALSE
    )
  }
  v <- as.vector(X %*% beta)
  if (is.null(h)) h <- .rot_h(v, 1/5)
  base <- .me_vector(X, y, beta, j, delta, h)
  me <- base$me
  use <- rep(TRUE, length(y))
  if (isTRUE(trimming)) use <- TrimmingIndicator(v, fit$trimming.level) == 1L
  comp <- .ks_components(fit, h = h)
  V <- if (length(fit$free.index)) comp$V else matrix(0, 0, 0)
  scores <- comp$scores

  one_group <- function(idx) {
    if (!length(idx)) return(c(Marg.Eff = NA_real_, Std.Err = NA_real_))
    d <- .finite_diff_ame(X, y, beta, fit$free.index, j, delta, h, idx)
    se <- .me_se(me, y, base$v, base$g0, h, base$shift, idx, d, V, scores)
    c(Marg.Eff = mean(me[idx]), Std.Err = se)
  }

  if (is.null(p.cutoffs)) {
    return(one_group(which(use)))
  }
  if (!is.numeric(p.cutoffs) || any(!is.finite(p.cutoffs)) ||
      any(p.cutoffs <= 0 | p.cutoffs >= 1)) {
    stop("`p.cutoffs` must be probabilities strictly between 0 and 1.", call. = FALSE)
  }
  p.cutoffs <- sort(unique(p.cutoffs))
  cuts <- stats::quantile(X[, j], p.cutoffs, names = FALSE)
  n_group <- length(p.cutoffs) + 1L
  out <- matrix(NA_real_, n_group, 2L, dimnames = list(
    paste0("G", seq_len(n_group)), c("Marg.Eff", "Std.Err")
  ))
  xj <- X[, j]
  for (g in seq_len(n_group)) {
    if (g == 1L) {
      in_g <- xj <= cuts[1L]
    } else if (g == n_group) {
      in_g <- xj > cuts[n_group - 1L]
    } else {
      in_g <- xj > cuts[g - 1L] & xj <= cuts[g]
    }
    out[g, ] <- one_group(which(use & in_g))
  }
  out
}

.classification_table <- function(y, yhat) {
  y <- factor(y, levels = c(0, 1))
  yhat <- factor(yhat, levels = c(0, 1))
  table(truth = y, predicted = yhat)
}

#' Bandwidth grid search
#'
#' Scores a grid of bandwidths by in-sample leave-one-out fit. The default
#' grid is \code{n.bandwidth} draws from \eqn{[h_0/3, 3 h_0]}, where
#' \eqn{h_0} is the Silverman \eqn{n^{-1/5}} bandwidth. Pass \code{bandwidth}
#' to score a fixed grid of any length.
#'
#' @param fit a fitted \code{semiBRM} object.
#' @param criterion \code{"McF.R2"}, \code{"accuracy"}, or \code{"precision"}.
#'   McFadden's pseudo R-squared uses the trimmed sample in both the model
#'   and the null log-likelihood. Accuracy and precision are computed from a
#'   0.5 threshold on a table that always has classes 0 and 1.
#' @param n.bandwidth size of the random grid. Ignored when \code{bandwidth}
#'   is supplied.
#' @param bandwidth optional numeric vector of bandwidths to score.
#' @return A list with \code{bandwidth.best}, \code{criterion.value},
#'   \code{criterion}, and the scoreboard \code{bandwidth}.
#' @export
#' @examples
#' set.seed(1)
#' n <- 60
#' x1 <- rnorm(n)
#' y <- as.integer(x1 + rnorm(n) > 0)
#' fit <- semiBRM(y ~ x1, control = list(iterlim = 5))
#' BandwidthGridSearch(fit, bandwidth = c(0.4, 0.8))
BandwidthGridSearch <- function(fit, criterion = c("McF.R2", "accuracy", "precision"),
                                n.bandwidth = 50, bandwidth = NULL) {
  if (!inherits(fit, "semiBRM")) stop("`fit` must be a semiBRM fit.", call. = FALSE)
  criterion <- match.arg(criterion)
  y <- fit$y
  v <- as.vector(fit$x %*% coef(fit))
  trim <- TrimmingIndicator(v, fit$trimming.level)
  n <- length(y)
  h0 <- .rot_h(v, 1/5)
  if (is.null(bandwidth)) {
    if (!is.numeric(n.bandwidth) || length(n.bandwidth) != 1L || n.bandwidth < 1) {
      stop("`n.bandwidth` must be a positive integer.", call. = FALSE)
    }
    h_grid <- sort(stats::runif(as.integer(n.bandwidth), min = h0 / 3, max = 3 * h0))
  } else {
    h_grid <- as.numeric(bandwidth)
    if (!length(h_grid) || any(!is.finite(h_grid)) || any(h_grid <= 0)) {
      stop("`bandwidth` must be a vector of positive finite numbers.", call. = FALSE)
    }
  }
  scoreboard <- cbind(bandwidth = h_grid, value = NA_real_)
  rownames(scoreboard) <- seq_along(h_grid)

  y_ <- y[trim == 1L]
  n_ <- length(y_)
  if (n_ < 2L) stop("Trimming retained fewer than two observations.", call. = FALSE)

  for (i in seq_along(h_grid)) {
    prob <- GaussianNadarayaWatsonEstimator(v, y, h_grid[i])
    prob_ <- prob[trim == 1L]
    prob_ <- pmin(pmax(prob_, 1e-12), 1 - 1e-12)
    if (criterion == "McF.R2") {
      logLik1 <- sum(ifelse(y_ == 1L, log(prob_), log(1 - prob_)))
      pbar <- min(max(mean(y_), 1e-12), 1 - 1e-12)
      logLik0 <- n_ * (pbar * log(pbar) + (1 - pbar) * log(1 - pbar))
      scoreboard[i, 2L] <- 1 - logLik1 / logLik0
    } else {
      yhat <- ifelse(prob_ >= 0.5, 1L, 0L)
      conf <- .classification_table(y_, yhat)
      if (criterion == "accuracy") {
        scoreboard[i, 2L] <- sum(diag(conf)) / sum(conf)
      } else {
        pos <- sum(conf[, "1"])
        scoreboard[i, 2L] <- if (pos == 0) NA_real_ else conf["1", "1"] / pos
      }
    }
  }
  ord <- order(scoreboard[, 2L], decreasing = TRUE, na.last = TRUE)
  best <- scoreboard[ord[1L], ]
  list(
    bandwidth.best = unname(best[1L]),
    criterion.value = unname(best[2L]),
    criterion = criterion,
    bandwidth = scoreboard
  )
}
