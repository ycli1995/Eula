
#' Combine two factors into a crossed factor
#'
#' Pastes the levels of `x` and `y` together, separated by `collapse`, and
#' returns the crossed factor of the two. The level space is the product of
#' `levels(x)` and `levels(y)`: combinations absent from the data are kept as
#' empty levels, while combinations that paste to the same string are merged
#' into a single level. The work is delegated to [interaction()], so missing
#' values propagate as `NA` instead of being pasted as the string "NA".
#'
#' @param x,y Factors, or objects factorised by [as.factor()], of the same
#'   length. Non-factor input is factorised first, hence the level order of
#'   such input follows `as.factor()`, i.e. it is sorted and, for character
#'   input, locale dependent.
#' @param collapse A single string used as the separator between a level of
#'   `x` and a level of `y`.
#' @param rev A logical flag controlling the level order. With `FALSE` the
#'   levels of `x` vary slowest, so all combinations of `y` for one level of
#'   `x` sit next to each other; with `TRUE` the levels of `y` vary slowest
#'   instead. Both orders coincide when either side has a single level.
#'
#' @return A factor of length `length(x)`. Values are always written as
#'   `<level of x><collapse><level of y>` whatever `rev` is, only the order of
#'   the levels changes. Combinations pasting to the same string share one
#'   level, so there are at most `nlevels(x) * nlevels(y)` levels.
#'
#' @seealso [interaction()]
#'
#' @examples
#' x <- factor(c("a", "a", "b"), levels = c("b", "a"))
#' y <- factor(c("1", "2", "2"))
#'
#' pasteFactors(x, y)
#' levels(pasteFactors(x, y))
#'
#' # `rev` only changes the level order, not the values
#' levels(pasteFactors(x, y, rev = TRUE))
#'
#' # missing values stay missing, they are not pasted as the string "NA"
#' pasteFactors(factor(c("a", NA)), factor(c("1", "1")))
#'
#' # a separator that makes two combinations paste to the same level
#' pasteFactors(factor(c("a_b", "a")), factor(c("c", "b_c")))
#'
#' @export
pasteFactors <- function(x, y, collapse = "_", rev = FALSE) {
  if (length(collapse) != 1L) {
    stop("`collapse` must be a single string.", call. = FALSE)
  }
  if (length(x) != length(y)) {
    stop("`x` and `y` must have the same length.", call. = FALSE)
  }
  x <- as.factor(x)
  y <- as.factor(y)
  out <- interaction(x, y, sep = collapse, drop = FALSE, lex.order = !rev)
  out
}
