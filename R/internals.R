.invert_sym <- function(A, tol = 1e-8) {
  A <- (A + t(A)) / 2
  ev <- eigen(A, symmetric = TRUE)
  if (any(!is.finite(ev$values))) {
    stop("Eigen-decomposition of the variance matrix failed.", call. = FALSE)
  }
  cutoff <- tol * max(1, max(abs(ev$values)))
  if (any(abs(ev$values) <= cutoff)) {
    stop("The variance matrix is numerically singular.", call. = FALSE)
  }
  ev$vectors %*% diag(1 / ev$values, nrow = length(ev$values)) %*% t(ev$vectors)
}

.invert_pd <- function(A, tol = 1e-8) {
  A <- (A + t(A)) / 2
  ev <- eigen(A, symmetric = TRUE)
  if (any(!is.finite(ev$values))) {
    stop("Eigen-decomposition of the information matrix failed.", call. = FALSE)
  }
  floor_lam <- tol * max(1, ev$values[1L])
  if (any(ev$values < floor_lam)) {
    warning(
      "The information matrix was not positive definite; non-positive eigenvalues were truncated.",
      call. = FALSE
    )
    ev$values <- pmax(ev$values, floor_lam)
  }
  ev$vectors %*% diag(1 / ev$values, nrow = length(ev$values)) %*% t(ev$vectors)
}

.rot_h <- function(v, power) {
  s <- stats::sd(v)
  if (!is.finite(s) || s <= 0) {
    stop("The index has zero variance, so the model is not identified.", call. = FALSE)
  }
  1.06 * s * length(v)^(-power)
}

.log_bandwidth_grid <- function(h0, n, arg = "n.bandwidth") {
  n <- suppressWarnings(as.integer(n)[1L])
  if (!is.finite(n) || n < 1L) {
    stop("`", arg, "` must be a positive integer.", call. = FALSE)
  }
  if (n == 1L) return(h0)
  exp(seq(log(h0 / 3), log(3 * h0), length.out = n))
}

.resolve_link_h <- function(fit, h, v = NULL) {
  if (is.null(v)) v <- as.vector(fit$x %*% coef(fit))
  if (is.null(h)) return(.rot_h(v, 1/5))
  if (is.character(h)) {
    if (length(h) == 1L && identical(h, "cv")) {
      return(select_bandwidth(fit)$bandwidth.best)
    }
    stop("`h` must be a positive number or \"cv\".", call. = FALSE)
  }
  h <- suppressWarnings(as.numeric(h)[1L])
  if (!is.finite(h) || h <= 0) {
    stop("`h` must be a positive number or \"cv\".", call. = FALSE)
  }
  h
}

.boot_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  stats::sd(x)
}

.beta_from_theta <- function(theta, k, anchor, anchor_sign, names) {
  beta <- numeric(k)
  beta[anchor] <- anchor_sign
  if (length(theta)) beta[-anchor] <- as.numeric(theta)
  names(beta) <- names
  beta
}

.coerce_y <- function(y) {
  y_levels <- NULL
  if (is.factor(y)) {
    if (nlevels(y) != 2L) {
      stop("A factor response must have exactly two levels.", call. = FALSE)
    }
    y_levels <- levels(y)
    yy <- as.integer(y) - 1L
  } else if (is.logical(y)) {
    yy <- as.integer(y)
  } else if (is.character(y)) {
    y <- factor(y)
    if (nlevels(y) != 2L) {
      stop("A character response must have exactly two distinct values.", call. = FALSE)
    }
    y_levels <- levels(y)
    yy <- as.integer(y) - 1L
  } else if (is.numeric(y)) {
    yy <- as.numeric(y)
    if (anyNA(yy)) {
      stop("Response contains missing values. Use the formula method with `na.action`.", call. = FALSE)
    }
    if (!all(yy %in% c(0, 1))) {
      stop("`y` must be binary (0/1), logical, or a two-level factor.", call. = FALSE)
    }
    yy <- as.integer(round(yy))
  } else {
    stop("Unsupported response type.", call. = FALSE)
  }
  if (any(!yy %in% c(0L, 1L))) stop("`y` must be binary.", call. = FALSE)
  list(y = yy, levels = y_levels)
}

.resolve_anchor <- function(normalize, X) {
  cn <- colnames(X)
  if (is.null(cn) || any(!nzchar(cn))) {
    cn <- paste0("X", seq_len(ncol(X)))
    colnames(X) <- cn
  }
  if (is.character(normalize)) {
    if (length(normalize) != 1L || !normalize %in% cn) {
      stop("`normalize` must name one column of the design matrix.", call. = FALSE)
    }
    idx <- match(normalize, cn)
  } else if (is.numeric(normalize) && length(normalize) == 1L) {
    idx <- as.integer(normalize)
    if (is.na(idx) || idx < 1L || idx > ncol(X)) {
      stop("`normalize` is outside the range of columns.", call. = FALSE)
    }
  } else {
    stop("`normalize` must be a column index or a column name.", call. = FALSE)
  }
  list(index = idx, name = cn[idx], X = X)
}

.pilot_coefficients <- function(X, y) {
  k <- ncol(X)
  X1 <- cbind(X, 1)
  b <- tryCatch(
    suppressWarnings(stats::glm.fit(X1, y, family = stats::binomial("probit")))$coefficients,
    error = function(e) NULL
  )
  if (is.null(b) || any(!is.finite(b[seq_len(k)]))) {
    b <- tryCatch(
      stats::lm.fit(X1, y)$coefficients,
      error = function(e) rep(NA_real_, k)
    )
  }
  b[seq_len(k)]
}

.resolve_anchor_sign <- function(sign, pilot_anchor) {
  if (is.numeric(sign)) {
    if (length(sign) != 1L || !(sign %in% c(-1, 1))) {
      stop("`sign` must be \"auto\", \"positive\", \"negative\", 1, or -1.", call. = FALSE)
    }
    return(as.numeric(sign))
  }
  sign <- match.arg(as.character(sign)[1L], c("auto", "positive", "negative"))
  if (sign == "positive") return(1)
  if (sign == "negative") return(-1)
  s <- sign(pilot_anchor)
  if (!is.finite(s) || s == 0) 1 else as.numeric(s)
}

.pilot_trim <- function(X, tau) {
  n <- nrow(X)
  keep <- rep(1L, n)
  for (j in seq_len(ncol(X))) {
    if (length(unique(X[, j])) > 2L) {
      keep <- keep * TrimmingIndicator(X[, j], tau)
    }
  }
  if (sum(keep) < max(10L, ncol(X) + 2L)) keep <- rep(1L, n)
  keep
}

.xlevels_from_frame <- function(terms, mf) {
  resp <- attr(terms, "response")
  rname <- if (resp > 0L) as.character(attr(terms, "variables")[[resp + 1L]]) else NULL
  xl <- list()
  for (nm in names(mf)) {
    if (!is.null(rname) && identical(nm, rname)) next
    if (is.factor(mf[[nm]])) xl[[nm]] <- levels(mf[[nm]])
  }
  if (!length(xl)) NULL else xl
}

.free_Z <- function(X, free) {
  n <- nrow(X)
  if (!length(free)) return(matrix(0, n, 0L))
  X[, free, drop = FALSE]
}

.ks_components <- function(object, h = NULL) {
  X <- object$x
  y <- object$y
  beta <- coef(object)
  free <- object$free.index
  p <- length(free)
  n <- length(y)
  v <- as.vector(X %*% beta)
  if (is.null(h)) h <- .rot_h(v, 1/5)
  Z <- .free_Z(X, free)
  if (p == 0L) {
    return(list(
      v = v, h = h, G = NULL, g = NULL, density = NULL,
      scores = matrix(0, n, 0L), V = matrix(0, 0, 0),
      Z = Z
    ))
  }
  st <- .ks_link_stats(y, v, Z, h, get_num_threads())
  G <- st$G
  G <- pmin(pmax(ifelse(is.finite(G), G, 0.5), 1e-8), 1 - 1e-8)
  g <- st$g
  g[!is.finite(g)] <- 0
  Zt <- Z - st$EZ
  Zt[!is.finite(Zt)] <- 0
  trim <- object$trimming.indicator
  if (is.null(trim) || length(trim) != n) trim <- rep(1, n)
  rawG <- st$G
  rawG[!is.finite(rawG)] <- 0.5
  w <- (y - rawG) * g / (G * (1 - G))
  w[!is.finite(w)] <- 0
  s <- matrix(0, n, p)
  for (k in seq_len(p)) s[, k] <- trim * w * Zt[, k]
  s[!is.finite(s)] <- 0
  colnames(s) <- names(beta)[free]
  Ihat <- crossprod(s) / n
  V <- .invert_pd(Ihat) / n
  dimnames(V) <- list(colnames(s), colnames(s))
  list(v = v, h = h, G = st$G, g = g, density = st$density,
       scores = s, V = V, Z = Z, Ztilde = Zt)
}

.quasi_scores <- function(object) {
  beta <- coef(object)
  free <- object$free.index
  X <- object$x
  y <- object$y
  n <- length(y)
  v <- as.vector(X %*% beta)
  h <- .rot_h(v, object$r)
  Z <- .free_Z(X, free)
  trim <- object$trimming.indicator
  if (is.null(trim)) trim <- rep(1, n)
  if (!length(free)) return(matrix(0, n, 0L))
  .ks_loglik_grad(y, v, Z, h, trim, get_num_threads())$score
}

.full_vcov <- function(object, Vfree) {
  beta <- coef(object)
  k <- length(beta)
  V <- matrix(0, k, k, dimnames = list(names(beta), names(beta)))
  free <- object$free.index
  if (length(free) && length(Vfree)) V[free, free] <- Vfree
  V
}

.design_from_newdata <- function(object, newdata) {
  if (is.null(newdata)) return(object$x)
  cn <- colnames(object$x)
  if (!is.null(object$terms)) {
    tt <- stats::delete.response(object$terms)
    mf <- stats::model.frame(
      tt, data = newdata, na.action = stats::na.pass,
      xlev = object$xlevels
    )
    X <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
  } else if (is.data.frame(newdata)) {
    if (!all(cn %in% names(newdata))) {
      stop(
        "newdata is missing: ",
        paste(setdiff(cn, names(newdata)), collapse = ", "),
        call. = FALSE
      )
    }
    X <- as.matrix(newdata[, cn, drop = FALSE])
  } else {
    X <- as.matrix(newdata)
  }
  storage.mode(X) <- "double"
  if (!is.null(colnames(X)) && !is.null(cn) && !identical(colnames(X), cn)) {
    if (!all(cn %in% colnames(X))) {
      stop("The design matrix columns do not match the fitted coefficients.", call. = FALSE)
    }
    X <- X[, cn, drop = FALSE]
  }
  if (ncol(X) != length(cn)) {
    stop("The design matrix has the wrong number of columns.", call. = FALSE)
  }
  colnames(X) <- cn
  X
}

.pad_na_predictions <- function(X, values) {
  ok <- stats::complete.cases(X)
  out <- rep(NA_real_, nrow(X))
  if (!any(ok)) return(out)
  if (length(values) == sum(ok)) {
    out[ok] <- values
  } else if (length(values) == nrow(X)) {
    out <- values
    out[!ok] <- NA_real_
  } else {
    stop("Prediction length does not match newdata.", call. = FALSE)
  }
  out
}
