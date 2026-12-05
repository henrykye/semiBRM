.pkgglobalenv <- new.env(parent = emptyenv())

.cran_core_limit <- function() {
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = "")
  nzchar(limit) && !tolower(limit) %in% c("false", "0")
}

.thread_cap <- function() {
  cap <- .Machine$integer.max
  omp <- Sys.getenv("OMP_THREAD_LIMIT", unset = "")
  if (nzchar(omp)) {
    omp_n <- suppressWarnings(as.integer(omp))
    if (!is.na(omp_n) && omp_n >= 1L) cap <- min(cap, omp_n)
  }
  if (.cran_core_limit()) cap <- min(cap, 2L)
  cap
}

.default_num_threads <- function() {
  cap <- .thread_cap()
  opt <- getOption("semiBRM.threads", default = NULL)
  if (!is.null(opt)) {
    n <- suppressWarnings(as.integer(opt))
    if (!is.na(n) && n >= 1L) return(as.integer(max(1L, min(n, cap))))
  }
  n <- parallel::detectCores(logical = FALSE)
  if (is.na(n) || n < 1L) n <- 1L
  n <- max(1L, as.integer(n) - 1L)
  as.integer(max(1L, min(n, cap)))
}

.register_marginaleffects <- function(...) {
  cls <- getOption("marginaleffects_model_classes", default = character())
  if (!("semiBRM" %in% cls)) {
    options(marginaleffects_model_classes = unique(c(cls, "semiBRM")))
  }
}

.onLoad <- function(libname, pkgname) {
  assign("num.threads", .default_num_threads(), envir = .pkgglobalenv)
  if (isNamespaceLoaded("marginaleffects")) .register_marginaleffects()
  setHook(packageEvent("marginaleffects", "onLoad"),
          .register_marginaleffects, action = "append")
}

#' Set the number of threads
#'
#' Sets how many OpenMP threads the kernel routines may use. The count is
#' always at least 1. Under \code{_R_CHECK_LIMIT_CORES_} it is capped at 2,
#' and it never exceeds \code{OMP_THREAD_LIMIT}.
#'
#' @param x a positive integer.
#' @return The thread count that was stored, invisibly.
#' @export
#' @examples
#' set_num_threads(1L)
#' get_num_threads()
set_num_threads <- function(x) {
  x <- as.integer(round(x))
  if (length(x) != 1L || is.na(x) || x < 1L) {
    stop("The number of threads must be a positive integer.", call. = FALSE)
  }
  cap <- .thread_cap()
  if (x > cap) {
    warning(
      sprintf("Thread count capped at %d by OMP_THREAD_LIMIT or CRAN check limits.", cap),
      call. = FALSE
    )
    x <- as.integer(cap)
  }
  assign("num.threads", x, envir = .pkgglobalenv)
  invisible(x)
}

#' Get the number of threads
#'
#' @return The positive integer thread count used by kernel routines.
#' @export
#' @examples
#' get_num_threads()
get_num_threads <- function() {
  n <- .pkgglobalenv$num.threads
  if (is.null(n)) {
    n <- .default_num_threads()
    assign("num.threads", n, envir = .pkgglobalenv)
  }
  n
}
