#' Subset an object
#'
#' A generic for subsetting objects along their observations (cells) and
#' variables (features), mirroring [subset()]. Dispatching on `object` lets a
#' class keep the auxiliary structures it carries in sync with the subsetted
#' data -- per-layer cell and feature maps, on-disk matrix handles, and so on.
#'
#' @param object An object to subset
#'
#' @param ... Arguments passed on to the individual methods
#'
#' @return A subsetted copy of `object`, of the same class as `object`
#'
#' @export
#'
#' @seealso [subset()]
subsetObj <- function(object, ...) {
  UseMethod("subsetObj", object)
}

#' @param cells A vector of observation (cell) names to keep, or the positions
#' of those observations; `NULL` keeps every observation
#'
#' @param features A vector of variable (feature) names to keep, or the
#' positions of those variables; `NULL` keeps every variable
#'
#' @param layers A vector of layer names to keep; `NULL` keeps every layer
#'
#' @details
#' `subsetObj.StdAssay()` slices the layers of a `StdAssay` -- and therefore of
#' its subclasses, such as `Assay5` and `Assay5T` -- in place, rather than
#' writing the sliced matrices back with `LayerData<-()`. On-disk handles such
#' as a `BPCells` cache therefore stay lazy, and the per-layer cell and feature
#' maps, the default layer and the feature metadata are updated in one pass,
#' which avoids the "different cells/features in new layer data" warnings that
#' `LayerData<-()` raises while a map is still about to be subsetted.
#'
#' A layer that shares no cell or no feature with the request cannot be
#' represented any more and is dropped, and a request that would leave the
#' assay without any layer is an error. The surviving cells and features keep
#' the order they have in `object`, as with [subset()].
#'
#' @importClassesFrom SeuratObject StdAssay
#' @method subsetObj StdAssay
#' @export
#' @rdname subsetObj
subsetObj.StdAssay <- function(
  object,
  cells = NULL,
  features = NULL,
  layers = NULL,
  ...
) {
  subset(object, cells = cells, features = features, layers = layers, ...)
}
