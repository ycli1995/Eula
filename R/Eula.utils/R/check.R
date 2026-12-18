#' @include verbose.R
NULL

#' @export
checkColumns <- function(x, cols) {
  if (length(cols) == 0) {
    stop("No column to check.")
  }
  miss <- setdiff(cols, colnames(x))
  if (length(miss) > 0) {
    miss <- paste(miss, collapse = ", ")
    stop("Missing columns for the input data:\n  ", miss)
  }
  invisible(NULL)
}

#' @export
checkKeys <- function(x, keys, allow.null = FALSE) {
  if (!is.list(x)) {
    stop("'x' must be a list.")
  }
  if (is.null(keys)) {
    keys <- character(0)
  }
  if (!is.character(keys)) {
    stop("'keys' must be a character vector.")
  }
  if (isTRUE(allow.null)) {
    # Only the names are checked, so a length-zero value is still a present key.
    keys <- keys[!keys %in% names(x)]
  } else {
    x <- x[keys]
    keys <- keys[lengths(x) == 0]
  }
  if (length(keys) == 0) {
    return(invisible(NULL))
  }
  keys <- paste(keys, collapse = ", ")
  stop("Missing keys for the input list:\n  ", keys)
}

#' Check if specific packages are installed
#'
#' @param packages A character vector including package names to check.
#' @param required Logical, whether or not the `packages` are necessary.
#' @param ... `r .dot_param` See [requireNamespace()].
#'
#' @returns
#' When any of `packages` is not installed, a warning or an error will be raised
#' according to `required`.
#'
#' @export
checkPackages <- function(packages = character(), required = TRUE, ...) {
  if (is.null(packages)) {
    packages <- character(0)
  }
  if (!is.character(packages)) {
    stop("'packages' must be a character vector.")
  }
  if (anyNA(packages) || any(!nzchar(packages))) {
    stop("'packages' must not contain NA or empty names.")
  }
  if (!is.logical(required) || length(required) != 1L || is.na(required)) {
    stop("'required' must be a single logical value.")
  }
  chk <- vapply(
    X = packages,
    FUN = requireNamespace,
    FUN.VALUE = logical(1L),
    quietly = TRUE,
    ...
  )
  not.found <- packages[!chk]
  if (length(not.found) == 0) {
    return(invisible(NULL))
  }
  not.found <- paste(not.found, collapse = ", ")
  e <- paste0("Required packages not found:\n ", not.found)
  if (required) {
    stop(e)
  }
  fastWarn(e)
}

#' @export
validCharacters <- function(x) {
  if (!is.atomic(x) || !is.null(dim(x))) {
    stop("'x' must be a one-dimensional vector.")
  }
  if (is.factor(x)) {
    x <- as.character(x)
  }
  nzchar(x, keepNA = FALSE) & !is.na(x)
}
