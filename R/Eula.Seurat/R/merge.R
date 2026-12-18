
#' @importFrom SeuratObject JoinLayers Misc<- RenameCells
#' @importFrom Seurat FindVariableFeatures GetAssay
#' 
#' @export 
MergeObject <- function(object.list, data.name = NULL) {
  if (inherits(object.list, "Seurat")) {
    return(object.list)
  }
  if (!inherits(object.list, "list")) {
    stop(
      "`object.list` must be a single Seurat object",
      " or a list of Seurat objects"
    )
  }
  data.name <- data.name %||% names(object.list)
  if (length(data.name) == 0) {
    data.name <- lapply(object.list, function(obj) levels(obj$orig.ident))
    if (any(lengths(data.name)) > 1) {
      stop("Some objects contain > 1 `orig.ident`.")
    }
    data.name <- Reduce(c, data.name)
  }
  if (length(data.name) != length(object.list)) {
    stop("Length of `data.name` must be equal to length of `object.list`.")
  }
  if (length(object.list) == 1) {
    object <- RenameCells(object.list[[1]], add.cell.id = data.name)
    return(object)
  }
  object <- merge(object.list[[1]], object.list[-1], add.cell.ids = data.name)
  if (inherits(GetAssay(object), "Assay5")) {
    object <- FindVariableFeatures(object, verbose = FALSE)
    object <- JoinLayers(object)
  }
  Misc(object, "fdata") <- Misc(object.list[[1]], "fdata")
  object
}
