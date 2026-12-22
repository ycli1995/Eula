
#' @importFrom SeuratObject AddMetaData Cells CreateAssay5Object CreateCentroids
#'                          CreateFOV CreateMolecules CreateSegmentation
#'                          CreateSeuratObject Misc<- 
#'
#' @export
load10xAtera <- function(
  data.dir,
  fov = "fov",
  assay = "Atera",
  mols.qv.threshold = 20,
  cell.centroids = TRUE,
  molecule.coordinates = FALSE,
  segmentations = NULL,
  cell.annotations = TRUE,
  genes = NULL,
  feature.types = NULL,
  bpcells.dir = NULL,
  morphology.image = FALSE,
  morphology.channel = "dapi",
  morphology.resolution = NULL,
  morphology.region = NULL,
  compact = TRUE
) {
  if (!is.null(segmentations)) {
    segmentations <- match.arg(
      segmentations,
      choices = c("nucleus", "cell"),
      several.ok = TRUE
    )
  }

  if (!cell.centroids && length(segmentations) == 0) {
    stop("Must load either centroids or cell/nucleus segmentations")
  }

  if (!is.null(feature.types)) {
    feature.types <- union(feature.types, "Gene Expression")
  }
  outs <- c(
    "matrix",
    "centroids",
    "segmentations",
    "nucleus_segmentations",
    "annotations",
    "morphology"
  )
  selected <- c(
    TRUE,
    cell.centroids,
    isTRUE("cell" %in% segmentations),
    isTRUE("nucleus" %in% segmentations),
    cell.annotations,
    morphology.image
  )
  outs <- outs[selected]
  data <- read10xAtera(
    data.dir = data.dir,
    outs = outs,
    mols.qv.threshold = mols.qv.threshold,
    feature.types = feature.types,
    bpcells.dir = bpcells.dir,
    morphology.channel = morphology.channel,
    morphology.resolution = morphology.resolution,
    morphology.region = morphology.region
  )
  mols.handle <- NULL
  if (molecule.coordinates) {
    mols.handle <- .AteraMoleculesHandle(
      data.dir = data.dir,
      mols.qv.threshold = mols.qv.threshold
    )
    if (!is.null(genes)) {
      data$microns <- .AteraFetchMolecules(handle = mols.handle, genes = genes)
    }
  }

  segmentations.key <- intersect(
    c("segmentations", "nucleus_segmentations"),
    names(data)
  )

  segmentations.data <- Filter(Negate(is.null), list(
    centroids = if (is.null(data$centroids)) {
      NULL
    } else {
      CreateCentroids(data$centroids)
    },
    segmentations = if (length(segmentations.key) > 0) {
      CreateSegmentation(data[[segmentations.key]], compact = compact)
    } else {
      NULL
    }
  ))

  coords <- CreateFOV(
    segmentations.data,
    assay = assay,
    molecules = if (is.null(data$microns)) {
      NULL
    } else {
      CreateMolecules(data$microns)
    }
  )

  slot.map <- c(
    `Deprecated Codeword` = "DeprecatedCodeword",
    `Unassigned Codeword` = "BlankCodeword",
    `Negative Control Codeword` = "ControlCodeword",
    `Negative Control Probe` = "ControlProbe",
    `Genomic Control` = "GenomicControl"
  )

  atera.obj <- CreateSeuratObject(
    counts = data$matrix[["Gene Expression"]],
    assay = assay
  )

  if (!is.null(data$metadata)) {
    Misc(atera.obj, "run_metadata") <- data$metadata
  }
  if (!is.null(data$var)) {
    atera.obj@misc$var <- data$var
  }
  
  extra.types <- intersect(names(slot.map), names(data$matrix))
  single.feature.types <- Filter(
    function(name) nrow(data$matrix[[name]]) == 1L,
    extra.types
  )
  for (name in setdiff(extra.types, single.feature.types)) {
    slot <- slot.map[name]
    atera.obj[[slot]] <- CreateAssay5Object(counts = data$matrix[[name]])
  }

  atera.obj <- subset(
    atera.obj,
    cells = intersect(Cells(atera.obj), Cells(coords))
  )
  coords <- subset(
    coords,
    cells = intersect(Cells(atera.obj), Cells(coords))
  )

  atera.obj[[fov]] <- coords

  if (!is.null(data$annotations)) {
    atera.obj <- AddMetaData(
      object = atera.obj,
      metadata = data$annotations[Cells(atera.obj), , drop = FALSE]
    )
  }

  for (name in single.feature.types) {
    # CreateAssay5Object errors on single-feature layers ("Layers must be
    # two-dimensional objects"), which would otherwise force falling back to
    # the legacy v3 Assay (CreateAssayObject) here -- but that class's
    # LayerData.Assay() validates its `cells` argument via
    # rlang::arg_match(..., multiple = TRUE) every time per-assay stats are
    # (re)computed (on creation, on every later subset(), etc.), and that
    # call doesn't scale: it's effectively unusable past a few thousand
    # cells, let alone the millions typical of a whole-tissue Atera run.
    # A single-feature "assay" isn't useful for standard per-feature
    # analysis anyway, so it's stashed as a plain matrix in Misc instead,
    # subset to the cells actually retained above.
    s <- paste0("atera.", slot.map[name])
    Misc(atera.obj, s) <- data$matrix[[name]][, Cells(atera.obj), drop = FALSE]
  }

  if (!is.null(mols.handle)) {
    Misc(atera.obj, "atera.molecules") <- list(
      handle = mols.handle,
      cache = data$microns,
      fov = fov
    )
  }

  if (!is.null(data$morphology)) {
    Misc(atera.obj, "atera.morphology") <- data$morphology
  }

  atera.obj
}

#' @importFrom progressr progressor
#' @export
read10xAtera <- function(
  data.dir,
  outs = c("matrix", "centroids"),
  mols.qv.threshold = 20,
  genes = NULL,
  feature.types = NULL,
  bpcells.dir = NULL,
  morphology.channel = "dapi",
  morphology.resolution = NULL,
  morphology.region = NULL
) {
  .AteraCheckDeps()
  all.outs <- c(
    "matrix",
    "centroids",
    "segmentations",
    "nucleus_segmentations",
    "annotations",
    "microns",
    "morphology"
  )
  outs <- match.arg(outs, choices = all.outs, several.ok = TRUE)

  data <- sapply(outs, function(otype) {
    switch(
      EXPR = otype,
      "matrix" = .read_atera_matrix(data.dir, bpcells.dir, feature.types),
      "centroids" = .read_atera_centroids(data.dir),
      "segmentations" = .read_atera_segmentations(data.dir, otype),
      "nucleus_segmentations" = .read_atera_segmentations(data.dir, otype),
      "annotations" = .read_atera_annotations(data.dir),
      "microns" = .read_atera_microns(data.dir, genes, mols.qv.threshold),
      "morphology" = .read_atera_morphology(
        data.dir,
        morphology.channel,
        morphology.resolution,
        morphology.region
      ),
      stop("Unknown Atera input type: ", otype)
    )
  }, simplify = FALSE, USE.NAMES = TRUE)
  feature.types <- c("feature_id", "feature_name", "feature_type")
  data$var <- .AteraReadFeatureInfo(data.dir, feature.types)

  metadata <- file.path(data.dir, "experiment.spatial")
  if (!file.exists(metadata) && requireNamespace("jsonlite", quietly = TRUE)) {
    return(data)
  }

  meta <- jsonlite::read_json(metadata)
  meta.names <- c(
    "run_name",
    "slide_name",
    "region_name",
    "chemistry_version",
    "num_cells",
    "num_transcripts"
  )
  data$metadata <- meta[intersect(names(meta), meta.names)]
  if (is.null(meta$panel_a)) {
    return(data)
  }

  data$metadata$panel_name <- meta$panel_a$panel_name
  data
}

#' @importFrom progressr progressor
.read_atera_matrix <- function(data.dir, bpcells.dir, feature.types = NULL) {
  pmtx <- progressor()
  pmtx(message = "Reading counts matrix", class = "sticky", amount = 0)

  bpcells.dir <- .ResolveBPCellsDir(bpcells.dir, data.dir, prefix = "atera")
  result <- .AteraReadCountsMatrix(
    data.dir = data.dir,
    feature.types = feature.types,
    bpcells.dir = bpcells.dir
  )

  pmtx(type = "finish")
  result
}

#' @importFrom progressr progressor
.read_atera_centroids <- function(data.dir) {
  pcents <- progressor()
  pcents(message = "Loading cell centroids", class = "sticky", amount = 0)

  zip.file <- file.path(data.dir, "cells.zarr.zip")
  zidx <- .AteraZipIndex(zip.file)
  con <- file(zip.file, "rb")
  on.exit(close(con), add = TRUE)

  cell_id <- .AteraDecodePackedId(.AteraReadArray(con, zidx, "cell_id"))
  cell_summary <- .AteraReadArray(con, zidx, "cell_summary")

  pcents(type = "finish")

  data.frame(
    x = cell_summary[, 1],
    y = cell_summary[, 2],
    cell = .AteraFormatId(cell_id)
  )
}

#' @importFrom progressr progressor
.read_atera_segmentations <- function(
  data.dir,
  otype = c("segmentations", "nucleus_segmentations")
) {
  otype <- match.arg(otype)
  pseg <- progressor()
  pseg(message = paste("Loading", otype), class = "sticky", amount = 0)

  zip.file <- file.path(data.dir, "cells.zarr.zip")
  zidx <- .AteraZipIndex(zip.file)
  con <- file(zip.file, "rb")
  on.exit(close(con), add = TRUE)

  cell_id <- .AteraFormatId(
    .AteraDecodePackedId(.AteraReadArray(con, zidx, "cell_id"))
  )
  set.idx <- if (otype == "segmentations") 1L else 0L
  df <- .AteraReadPolygonSet(con, zidx, set.idx, cell_id)

  pseg(type = "finish")

  df
}

#' @importFrom progressr progressor
.read_atera_annotations <- function(data.dir) {
  pann <- progressor()
  pann(message = "Loading cell annotations", class = "sticky", amount = 0)

  result <- .AteraReadCellAnnotations(data.dir = data.dir)

  pann(type = "finish")

  result
}

#' @importFrom progressr progressor
.read_atera_microns <- function(
  data.dir,
  genes = NULL,
  mols.qv.threshold = 20
) {
  pmicrons <- progressor()
  pmicrons(
    message = "Loading transcript coordinates",
    class = "sticky",
    amount = 0
  )

  handle <- .AteraMoleculesHandle(
    data.dir = data.dir,
    mols.qv.threshold = mols.qv.threshold
  )
  df <- .AteraFetchMolecules(handle = handle, genes = genes)

  pmicrons(type = "finish")

  df
}

#' @importFrom progressr progressor
.read_atera_morphology <- function(
  data.dir,
  channel = "dapi",
  resolution = NULL,
  region = NULL
) {
  pmorph <- progressor()
  pmorph(message = "Loading morphology image", class = "sticky", amount = 0)

  result <- .AteraReadMorphologyImage(
    data.dir = data.dir,
    channel = channel,
    resolution = resolution,
    region = region
  )

  pmorph(type = "finish")

  result
}

#' Read a 10x Genomics feature-barcode matrix directory
#'
#' Reads one Cell Ranger / Space Ranger MEX directory with the same
#' feature/barcode selection rules as \code{\link[Seurat]{Read10X}}: feature
#' names are taken from column \code{gene.column} of \code{features.tsv.gz}
#' (or of the pre-v3 \code{genes.tsv}), \code{NA} feature names fall back to
#' the opposite column, \code{unique.features} makes feature names unique,
#' cell names are taken from column \code{cell.column} of
#' \code{barcodes.tsv[.gz]}, and a features file that declares several feature
#' types yields one matrix per type.
#'
#' The matrix itself is either loaded into memory, or -- when
#' \code{bpcells.dir} asks for it -- streamed into an on-disk \code{BPCells}
#' matrix directory and returned as a lazily evaluated \code{BPCells}
#' \code{IterableMatrix}. The \code{BPCells} backend never materializes the
#' whole matrix in memory, which is the only practical option for MEX
#' directories carrying hundreds of millions to billions of non-zero entries.
#'
#' @param data.dir Path to a single 10x MEX directory, i.e. one holding
#'   \code{matrix.mtx[.gz]}, \code{barcodes.tsv[.gz]} and
#'   \code{features.tsv.gz} (or \code{genes.tsv}).
#' @param gene.column Column of \code{features.tsv.gz}/\code{genes.tsv} used
#'   as feature names; \code{2} (gene symbols) by default.
#' @param cell.column Column of \code{barcodes.tsv[.gz]} used as cell names;
#'   only relevant for multi-column barcode files.
#' @param unique.features Make feature names unique via \code{make.unique()},
#'   i.e. duplicated names get \code{.1}, \code{.2}, ... suffixes. With
#'   \code{FALSE} duplicates are kept as they are; the on-disk backend still
#'   attaches the (duplicated) feature names, where
#'   \code{Seurat::Read10X()} drops the names altogether.
#' @param bpcells.dir Matrix backend selector, resolved by
#'   \code{.ResolveBPCellsDir()} exactly like every other loader of the
#'   package. \code{FALSE} (default) loads the whole matrix into memory
#'   through \code{Seurat::Read10X()} and never requires \code{BPCells}.
#'   \code{NULL} asks for the session's default on-disk cache,
#'   \code{tempdir()/read10xMtx_bpcells/<data.dir>}, and falls back to
#'   in-memory loading with a one-time message when \code{BPCells} is not
#'   installed. Any given path is used verbatim as the cache root. The matrix
#'   itself is written to
#'   \code{<bpcells.dir>/matrix_gene<N>_cell<M>_<unique|dup>}, the naming
#'   options being part of the directory name so that reads differing in them
#'   get their own cache instead of invalidating each other; a complete matrix
#'   directory already present there is reused instead of being rewritten, so
#'   repeated reads of one MEX directory share its cache.
#'
#' @return A \code{dgCMatrix} when the matrix is loaded into memory, or a
#'   \code{BPCells} \code{IterableMatrix} when an on-disk backend is
#'   requested. If the features file declares more than one feature type, a
#'   named list holding one such matrix per type is returned instead, with
#'   \code{"Gene Expression"} first.
#'
#' @importFrom Seurat Read10X
#' @export
read10xMtx <- function(
  data.dir,
  gene.column = 2,
  cell.column = 1,
  unique.features = TRUE,
  bpcells.dir = FALSE
) {
  if (!is.character(data.dir) || length(data.dir) != 1L) {
    stop("'data.dir' must be a single directory path")
  }
  data.dir <- tools::file_path_as_absolute(data.dir)
  if (!isFALSE(bpcells.dir) && !is.null(bpcells.dir)) {
    if (!is.character(bpcells.dir) || length(bpcells.dir) != 1L) {
      stop("'bpcells.dir' must be FALSE, NULL, or a single directory path")
    }
  }

  # Resolve the backend once, with the package-wide bpcells.dir policy: FALSE
  # opts out of BPCells entirely, NULL asks for the session's default cache
  # directory (falling back to memory when BPCells is missing), and an
  # explicit path is used verbatim -- see .ResolveBPCellsDir for the details,
  # including the one-time warning and the BPCells requirement.
  bpcells.dir <- .ResolveBPCellsDir(
    bpcells.dir = bpcells.dir,
    data.dir = data.dir,
    prefix = "read10xMtx"
  )

  # In-memory backend: nothing to reimplement, Seurat::Read10X already is the
  # reference implementation of the feature/barcode rules documented above.
  if (is.null(bpcells.dir)) {
    return(
      Read10X(
        data.dir = data.dir,
        gene.column = gene.column,
        cell.column = cell.column,
        unique.features = unique.features
      )
    )
  }

  paths <- .read10xMtxPaths(data.dir)
  features <- .read10xMtxFeatures(
    path = paths$features,
    gene.column = gene.column,
    unique.features = unique.features
  )
  cells <- .read10xMtxBarcodes(
    path = paths$barcodes,
    cell.column = cell.column
  )

  dir.create(bpcells.dir, showWarnings = FALSE, recursive = TRUE)
  # The naming options are part of the directory name: they decide the row and
  # column names stored in the cache, so reads differing in them must not
  # share (and thereby silently overwrite) one matrix directory.
  cache.path <- file.path(
    bpcells.dir,
    paste0(
      "matrix_gene", gene.column,
      "_cell", cell.column,
      if (isTRUE(unique.features)) "_unique" else "_dup"
    )
  )
  if (file.exists(file.path(cache.path, "version"))) {
    message("Reusing BPCells matrix at ", cache.path)
    mat <- BPCells::open_matrix_dir(dir = cache.path)
    if (nrow(mat) != length(features$labels) || ncol(mat) != length(cells)) {
      stop(
        "BPCells matrix at ", cache.path, " does not match ", data.dir,
        " (expected ", length(features$labels), " x ", length(cells),
        ", found ", nrow(mat), " x ", ncol(mat), "); remove it to re-import"
      )
    }
  } else {
    if (dir.exists(cache.path)) {
      stop(
        cache.path, " exists but is not a complete BPCells matrix directory; ",
        "remove it to re-import"
      )
    }
    message("Writing BPCells matrix to ", cache.path)
    mat <- BPCells::import_matrix_market(
      mtx_path = paths$matrix,
      outdir = cache.path,
      row_names = features$labels,
      col_names = cells
    )
  }

  .read10xMtxSplitByType(mat = mat, types = features$types)
}

#' Locate the matrix, features and barcodes files of a 10x MEX directory
#'
#' Pre-v3 directories hold uncompressed \code{matrix.mtx}/\code{barcodes.tsv}
#' plus \code{genes.tsv}, everything from v3 on is gzipped.
#'
#' @return A list with elements \code{matrix}, \code{features} and
#'   \code{barcodes} (file paths).
#'
#' @keywords internal
#' @noRd
.read10xMtxPaths <- function(data.dir) {
  gene.loc <- file.path(data.dir, "genes.tsv")
  pre.ver3 <- file.exists(gene.loc)
  paths <- if (pre.ver3) {
    list(
      matrix = file.path(data.dir, "matrix.mtx"),
      features = gene.loc,
      barcodes = file.path(data.dir, "barcodes.tsv")
    )
  } else {
    list(
      matrix = file.path(data.dir, "matrix.mtx.gz"),
      features = file.path(data.dir, "features.tsv.gz"),
      barcodes = file.path(data.dir, "barcodes.tsv.gz")
    )
  }
  # One check per required file, in the same order and with the same wording
  # as Seurat::Read10X
  missing.msg <- c(
    barcodes = "Barcode file missing. Expecting ",
    features = "Gene name or features file missing. Expecting ",
    matrix = "Expression matrix file missing. Expecting "
  )
  for (kind in names(missing.msg)) {
    if (!file.exists(paths[[kind]])) {
      stop(missing.msg[[kind]], basename(paths[[kind]]))
    }
  }
  paths
}

.read10xTsv <- function(path) {
  data <- if (requireNamespace("data.table", quietly = TRUE)) {
    data.table::fread(path, header = FALSE, data.table = FALSE)
  } else {
    read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  }
  data
}

#' Read the cell names of a 10x MEX directory
#'
#' @return A character vector of cell names, in matrix column order.
#'
#' @keywords internal
#' @noRd
.read10xMtxBarcodes <- function(path, cell.column = 1) {
  barcodes <- .read10xTsv(path)
  cells <- barcodes[[cell.column]]
  if (anyNA(cells)) {
    stop(
      "Cell names in ", basename(path), " contain NA in column ",
      cell.column
    )
  }
  as.character(cells)
}

#' Read the feature names (and feature types) of a 10x MEX directory
#'
#' Mirrors the naming rules of \code{Seurat::Read10X}: \code{NA} names are
#' replaced by the opposite column, and \code{unique.features} applies
#' \code{make.unique()} to the full vector *before* any per-type split, so the
#' names are identical to the ones \code{Seurat::Read10X} would produce.
#'
#' @return A list with elements \code{labels} (character vector of feature
#'   names, in matrix row order) and \code{types} (a factor holding the third
#'   features column, or \code{NULL} when the file has at most two columns).
#'
#' @keywords internal
#' @noRd
.read10xMtxFeatures <- function(path, gene.column = 2, unique.features = TRUE) {
  features <- .read10xTsv(path)
  if (gene.column > ncol(features)) {
    stop(
      "gene.column was set to ", gene.column, " but ", basename(path),
      " only has ", ncol(features), " columns.",
      " Try setting the gene.column argument to a value <= to ",
      ncol(features), "."
    )
  }
  labels <- as.character(features[[gene.column]])
  na.labels <- is.na(labels)
  if (any(na.labels)) {
    warning(
      "Some features names are NA. Replacing NA names with ID from the ",
      "opposite column requested",
      call. = FALSE,
      immediate. = TRUE
    )
    replacement <- if (gene.column == 2L) 1L else 2L
    labels[na.labels] <- as.character(features[[replacement]][na.labels])
  }
  if (unique.features) {
    labels <- make.unique(labels)
  }
  list(
    labels = labels,
    types = if (ncol(features) > 2L) factor(features[[3]]) else NULL
  )
}

#' Split one MEX matrix into one matrix per feature type
#'
#' Cells from \code{features.tsv.gz} for multi-modal 10x runs (e.g. gene
#' expression plus antibody capture) are stored as a single matrix whose rows
#' carry the feature type. \code{Seurat::Read10X} returns such a matrix as a
#' list of matrices, one per type; this does the same for either backend, and
#' leaves single-type data untouched.
#'
#' @return \code{mat} itself, or a named list of row-subsets of \code{mat}
#'   (same backend as \code{mat}), \code{"Gene Expression"} first.
#'
#' @keywords internal
#' @noRd
.read10xMtxSplitByType <- function(mat, types) {
  if (is.null(types)) {
    return(mat)
  }
  lvls <- levels(types)
  if (length(lvls) < 2L) {
    return(mat)
  }
  if ("Protein Expression" %in% lvls) {
    message(
      "Xenium protein expression detected, but no scaling factor is ",
      "supplied with the MEX matrices (vs HDF5). The loaded matrix is ",
      "scaled by a constant from the original values."
    )
  }
  message(
    "10X data contains more than one type and is being returned as a list ",
    "containing matrices of each type."
  )
  expr.name <- "Gene Expression"
  if (expr.name %in% lvls) {
    lvls <- c(expr.name, setdiff(lvls, expr.name))
  }
  result <- lapply(lvls, function(lvl) mat[types == lvl, ])
  names(result) <- lvls
  result
}
