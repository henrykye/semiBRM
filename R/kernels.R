#' Trimming indicator
#'
#' Interior points of \code{x} receive 1 and boundary points receive 0.
#' A point is interior when it lies strictly between the \code{f} and
#' \code{1 - f} sample quantiles. For a matrix, a row is interior only if
#' every column is interior.
#'
#' @param x a numeric vector or matrix.
#' @param f trimming level in \eqn{(0, 0.5)}.
#' @return An integer vector of ones and zeros with one entry per row of \code{x}.
#' @export
#' @examples
#' TrimmingIndicator(rnorm(30), 0.1)
TrimmingIndicator <- function(x, f) {
  if (!is.numeric(f) || length(f) != 1L || !is.finite(f) || f <= 0 || f >= 0.5) {
    stop("`f` must be a single number strictly between 0 and 0.5.", call. = FALSE)
  }
  if (is.vector(x) || (is.atomic(x) && is.null(dim(x)))) {
    x <- as.numeric(x)
    qs <- stats::quantile(x, c(f, 1 - f), names = FALSE, type = 7)
    tm <- rep(0L, length(x))
    tm[x > qs[1L] & x < qs[2L]] <- 1L
    return(tm)
  }
  x <- as.matrix(x)
  tm <- rep(1L, nrow(x))
  for (j in seq_len(ncol(x))) {
    tm <- tm * TrimmingIndicator(x[, j], f)
  }
  tm
}

#' Nadaraya-Watson estimator with a Gaussian kernel
#'
#' Estimates \eqn{E[y \mid x]} with a Gaussian Nadaraya-Watson kernel.
#' If \code{args} is omitted, the leave-one-out estimator is returned.
#' Probabilities are \code{NA} when every kernel weight underflows, rather
#' than \code{NaN} from a \code{0/0} ratio.
#'
#' @param x numeric vector or matrix of training covariates.
#' @param y numeric response of the same length as \code{nrow(x)}.
#' @param h positive bandwidth. A scalar is recycled across columns of a matrix \code{x}.
#' @param args optional evaluation points. A vector is used for univariate \code{x};
#'   a matrix with the same number of columns as \code{x} is used otherwise.
#' @return Numeric vector of conditional-expectation estimates.
#' @export
#' @examples
#' n <- 40
#' x <- rnorm(n)
#' y <- x + rnorm(n)
#' h <- stats::sd(x) * n^(-1/5)
#' GaussianNadarayaWatsonEstimator(x, y, h, args = 0)
GaussianNadarayaWatsonEstimator <- function(x, y, h, args = NULL) {
  if (!is.numeric(y) || !is.null(dim(y))) {
    stop("`y` must be a numeric vector.", call. = FALSE)
  }
  y <- as.numeric(y)
  nt <- get_num_threads()
  if (is.matrix(x)) {
    storage.mode(x) <- "double"
    if (nrow(x) != length(y)) stop("`y` and `x` have different numbers of rows.", call. = FALSE)
    h <- as.numeric(h)
    if (length(h) == 1L) h <- rep(h, ncol(x))
    if (length(h) != ncol(x)) {
      stop("`h` must have length 1 or ncol(x).", call. = FALSE)
    }
    if (is.null(args)) {
      return(.GaussianMultivarLeaveOneOutOMP(y, x, h, nt))
    }
    args <- as.matrix(args)
    storage.mode(args) <- "double"
    if (ncol(args) != ncol(x)) {
      stop("`args` must have the same number of columns as `x`.", call. = FALSE)
    }
    return(.GaussianMultivarOMP(y, x, args, h, nt))
  }
  if (!is.numeric(x)) stop("`x` must be numeric.", call. = FALSE)
  x <- as.numeric(x)
  if (length(x) != length(y)) stop("`y` and `x` must have the same length.", call. = FALSE)
  h <- as.numeric(h)[1L]
  if (is.null(args)) {
    return(.GaussianUnivarLeaveOneOutOMP(y, x, h, nt))
  }
  .GaussianUnivarOMP(y, x, as.numeric(args), h, nt)
}
