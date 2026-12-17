#' Check that the \code{BPCells} package is installed; only called when a
#' \code{bpcells.dir} cache is actually requested
#'
#' @keywords internal
#' @noRd
.CheckBPCellsDeps <- function() {
  if (!requireNamespace("BPCells", quietly = TRUE)) {
    stop("Reading/writing a bpcells.dir cache requires the 'BPCells' package")
  }
}
