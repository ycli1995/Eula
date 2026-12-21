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

  bpcells.dir <- .AteraResolveBPCellsDir(bpcells.dir, data.dir)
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
