#' Check that the packages required to read Atera outputs are installed
#'
#' @keywords internal
#' @noRd
.AteraCheckDeps <- function() {
  pkgs <- c("blosc", "jsonlite", "data.table", "zip")
  have <- vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)
  if (all(have)) {
    return(invisible())
  }
  stop(
    "Reading Atera outputs requires the following package(s): ",
    paste(pkgs[!have], collapse = ", "),
    call. = FALSE
  )
}

#' Resolve the effective \code{bpcells.dir} to use, applying the
#' always-on-by-default policy: \code{NULL} (the parameter default) means
#' "cache on disk via BPCells if it's installed", falling back to in-memory
#' matrices with a one-time message if it isn't. Passing \code{FALSE}
#' explicitly opts out of BPCells entirely (plain in-memory matrices, no
#' dependency on the package). Any other value is used as-is, as an explicit
#' cache directory (and requires \code{BPCells} to be installed).
#'
#' @keywords internal
#' @noRd
.AteraResolveBPCellsDir <- function(bpcells.dir, data.dir) {
  if (isFALSE(bpcells.dir)) {
    return(NULL)
  }
  if (is.null(bpcells.dir)) {
    if (requireNamespace("BPCells", quietly = TRUE)) {
      return(.AteraDefaultBPCellsDir(data.dir = data.dir))
    }
    .AteraWarnOnceNoBPCells()
    return(NULL)
  }
  .CheckBPCellsDeps()
  bpcells.dir
}

#' Emit a one-time (per session) message when falling back to in-memory
#' matrices because BPCells isn't installed
#'
#' @keywords internal
#' @noRd
.AteraWarnOnceNoBPCells <- function() {
  opt <- "Seurat.atera.warned_no_bpcells"
  if (isTRUE(getOption(opt))) {
    return(invisible())
  }
  message(
    "Package 'BPCells' is not installed; loading Atera counts matrices ",
    "in-memory instead of on-disk. Install 'BPCells' for lazy, on-disk-",
    "backed loading (recommended for large bundles), or pass ",
    "`bpcells.dir = FALSE` to silence this message and always load in-",
    "memory."
  )
  options(structure(list(TRUE), names = opt))
}

#' Default, session-scoped \code{bpcells.dir} used when the caller hasn't
#' specified one: a subdirectory of \code{tempdir()} keyed off
#' \code{data.dir}, so repeated \code{LoadAtera()}/\code{ReadAtera()} calls
#' against the same bundle within a session reuse the same on-disk cache.
#'
#' @keywords internal
#' @noRd
.AteraDefaultBPCellsDir <- function(data.dir) {
  file.path(
    tempdir(), "atera_bpcells",
    .AteraSanitizeName(normalizePath(data.dir, mustWork = FALSE))
  )
}

#' Turn a feature type name (eg \dQuote{Negative Control Probe}) into a
#' filesystem-safe directory name for use under \code{bpcells.dir}
#'
#' @keywords internal
#' @noRd
.AteraSanitizeName <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

#' Decode a two-column (low, high) packed-uint32 id array (a matrix, as
#' returned by \code{.AteraReadArray}) into a single double id per row,
#' mapping the "all bits set" sentinel to NA (unassigned). Ids that were
#' stored as a plain (already-scalar) array are returned as-is.
#'
#' @keywords internal
#' @noRd
.AteraDecodePackedId <- function(ids) {
  if (!is.matrix(x = ids)) {
    return(ids)
  }
  sentinel <- 2^32 - 1
  unassigned <- ids[, 1] == sentinel & ids[, 2] == sentinel
  decoded <- ids[, 1] + ids[, 2] * 2^32
  decoded[unassigned] <- NA
  decoded
}

#' Read per-cell Azimuth annotations (\code{azimuth_*} columns of \code{obs})
#' from \code{cell_feature_matrix.zarr.zip}, if available
#'
#' @return A data frame of annotations with formatted cell ids as row names,
#' or \code{NULL} if the file or any Azimuth columns are absent
#'
#' @keywords internal
#' @noRd
.AteraReadCellAnnotations <- function(data.dir) {
  zip.file <- file.path(data.dir, "cell_feature_matrix.zarr.zip")
  if (!file.exists(zip.file)) {
    return(NULL)
  }
  zidx <- .AteraZipIndex(zip.file)
  columns <- grep(
    pattern = "^azimuth_",
    x = .AteraGroupEntries(zidx, "obs"),
    value = TRUE
  )
  if (length(columns) == 0L) {
    return(NULL)
  }
  con <- file(zip.file, "rb")
  on.exit(close(con), add = TRUE)
  obs <- .AteraReadFlatGroup(con, zidx, "obs", columns = c("cell_id", columns))
  rownames(obs) <- .AteraFormatId(.AteraDecodePackedId(obs$cell_id))
  obs[, columns, drop = FALSE]
}

#' Read one of Atera's flat (non-gridded) segmentation polygon sets
#' (\code{polygon_sets/0} = nucleus, \code{polygon_sets/1} = cell) into a
#' long-format data frame of \code{cell}/\code{x}/\code{y}, one row per
#' polygon vertex, joined against \code{cell.id} (a formatted, decoded
#' \code{cell_id} vector read from the same \code{cells.zarr.zip}) by
#' 0-based row index -- not assumed to be in the same row order as any
#' other file
#'
#' Every polygon's last stored vertex is a closing duplicate of its first
#' vertex (\code{x} always matches exactly), and in the majority of polygons
#' that duplicate's \code{y} is corrupted to exactly \code{0} in Atera's own
#' \code{vertices} array. Since consumers (eg \code{geom_polygon}, \code{sf})
#' already close rings back to the first vertex, that last vertex is dropped
#' here rather than propagating the corrupted coordinate.
#' When \code{cells} is supplied, only vertex chunks containing polygons
#' for those cell IDs are read, and only selected polygons are expanded.
#'
#' @keywords internal
#' @noRd
.AteraReadPolygonSet <- function(con, zidx, set.idx, cell.id, cells = NULL) {
  base <- paste0("polygon_sets/", set.idx)
  cell_index <- .AteraReadArray(con, zidx, paste0(base, "/cell_index"))
  rows <- if (is.null(cells)) {
    seq_along(cell_index)
  } else {
    which(cell.id[cell_index + 1L] %in% cells)
  }
  if (length(rows) == 0L) {
    return(data.frame(cell = character(0), x = numeric(0), y = numeric(0)))
  }
  num_vertices <- .AteraReadArray(
    con = con,
    zidx = zidx,
    array.path = paste0(base, "/num_vertices")
  )[rows] - 1L
  if (length(rows) == length(cell_index)) {
    vertices <- .AteraReadArray(con, zidx, paste0(base, "/vertices"))
  } else {
    meta <- .AteraReadJSON(con, zidx, paste0(base, "/vertices/.zarray"))
    row.groups <- split(rows, (rows - 1L) %/% meta$chunks[1L])
    vertics <- lapply(row.groups, function(idx) {
      lo <- idx[1L]
      block <- .AteraReadArray(
        con, zidx, paste0(base, "/vertices"),
        row.range = c(lo, idx[length(idx)])
      )
      block[idx - lo + 1L, , drop = FALSE]
    })
    vertices <- do.call(rbind, vertics)
  }
  cell_index <- cell_index[rows]

  n <- nrow(vertices)
  poly.idx <- rep(seq_len(n), num_vertices)
  vert.idx <- sequence(num_vertices)
  col.x <- (vert.idx - 1L) * 2L + 1L
  col.y <- (vert.idx - 1L) * 2L + 2L

  data.frame(
    cell = cell.id[cell_index[poly.idx] + 1L],
    x = vertices[cbind(poly.idx, col.x)],
    y = vertices[cbind(poly.idx, col.y)]
  )
}

#' Read the Atera counts matrix (\code{csc_cell_feature_matrix.zarr.zip}),
#' optionally restricted to a subset of feature types and optionally backed
#' by an on-disk \code{BPCells} cache.
#'
#' \code{var/feature_type} is row-contiguous in this file (each feature type
#' occupies one contiguous run of rows), so each requested feature type is
#' translated into a single contiguous row-range; that is in turn translated
#' (via a full, but trivially small, read of \code{X/indptr}) into nnz
#' element-ranges, and only those \code{X/data}/\code{X/indices} chunks are
#' decoded via \code{.AteraReadArray}'s \code{row.range} chunk-skipping. Each
#' feature type's row-range is further split into bounded-size row batches
#' (\code{.AteraBuildFeatureTypeMatrix}) so that building/caching even a
#' multi-billion-entry feature type stays within a few GB of peak memory.
#'
#' When \code{bpcells.dir} is set and every requested feature type already has
#' a cache directory under it, the zarr file is not read at all beyond the
#' (tiny) \code{var/feature_type} column needed to validate the requested
#' feature type names.
#'
#' @return A named list of matrices (one per feature type), each either a
#' \link[Matrix:dgCMatrix-class]{sparse matrix} or, when cached/written via
#' \code{bpcells.dir}, a \code{BPCells} \code{IterableMatrix}.
#'
#' @keywords internal
#' @noRd
.AteraReadCountsMatrix <- function(
  data.dir,
  feature.types = NULL,
  bpcells.dir = NULL,
  nnz.batch = 5e7
) {
  zip.file <- list.files(
    path = data.dir,
    pattern = "csc_cell_feature_matrix.zarr.zip",
    full.names = TRUE
  )[1]
  zidx <- .AteraZipIndex(zip.file)
  con <- file(zip.file, "rb")
  on.exit(close(con), add = TRUE)

  ft.factor <- .AteraReadCategorical(con, zidx, "var/feature_type")
  ft.chr <- as.character(ft.factor)
  rl <- rle(ft.chr)
  ends <- cumsum(rl$lengths)
  starts <- ends - rl$lengths + 1L

  all.types <- rl$values
  if (is.null(feature.types)) {
    target.types <- all.types
  } else {
    unknown <- setdiff(feature.types, all.types)
    if (length(unknown) > 0L) {
      stop(
        "Unknown Atera feature type(s): ",
        paste(unknown, collapse = ", "),
        call. = FALSE
      )
    }
    target.types <- feature.types
  }

  result <- vector(mode = "list", length = length(target.types))
  names(result) <- target.types
  need.build <- character(0)
  for (ft in target.types) {
    cache.path <- NULL
    if (!is.null(bpcells.dir)) {
      cache.path <- file.path(bpcells.dir, .AteraSanitizeName(ft))
    }
    if (!is.null(cache.path) && dir.exists(cache.path)) {
      .CheckBPCellsDeps()
      result[[ft]] <- BPCells::open_matrix_dir(dir = cache.path)
    } else {
      need.build <- c(need.build, ft)
    }
  }
  if (length(need.build) == 0L) {
    return(result)
  }

  var <- .AteraReadFlatGroup(
    con = con,
    zidx = zidx,
    group.path = "var",
    columns = c("feature_name", "feature_type")
  )
  obs <- .AteraReadFlatGroup(
    con = con,
    zidx = zidx,
    group.path = "obs",
    columns = "cell_id"
  )
  cell.ids <- .AteraFormatId(.AteraDecodePackedId(obs$cell_id))

  x.indptr <- .AteraReadArray(con, zidx, "X/indptr")

  if (!is.null(bpcells.dir)) {
    dir.create(bpcells.dir, showWarnings = FALSE, recursive = TRUE)
  }
  for (ft in need.build) {
    ft.i <- match(ft, rl$values)
    cache.path <- NULL
    if (!is.null(bpcells.dir)) {
      cache.path <- file.path(bpcells.dir, .AteraSanitizeName(ft))
    }
    result[[ft]] <- .AteraBuildFeatureTypeMatrix(
      con = con,
      zidx = zidx,
      x.indptr = x.indptr,
      r1 = starts[ft.i],
      r2 = ends[ft.i],
      var = var,
      cell.ids = cell.ids,
      bpcells.dir = bpcells.dir,
      cache.path = cache.path,
      nnz.budget = nnz.batch
    )
  }
  result
}

.AteraReadFeatureInfo <- function(data.dir, feature.types = NULL) {
  zip.file <- list.files(
    path = data.dir,
    pattern = "csc_cell_feature_matrix.zarr.zip",
    full.names = TRUE
  )[1]
  zidx <- .AteraZipIndex(zip.file)
  con <- file(zip.file, "rb")
  on.exit(close(con), add = TRUE)
  .AteraReadFlatGroup(con, zidx, group.path = "var", columns = feature.types)
}

#' Decode a single feature (\code{X} row) sub-range \code{sr1:sr2} of the
#' counts matrix into an in-memory sparse matrix, named/dimensioned
#' consistently with the full matrix (all cells as columns)
#'
#' @keywords internal
#' @noRd
.AteraReadRowBlockMatrix <- function(
  con,
  zidx,
  x.indptr,
  sr1, sr2,
  var,
  cell.ids
) {
  nnz.start <- x.indptr[sr1] + 1L
  nnz.end <- x.indptr[sr2 + 1L]
  row.range <- c(nnz.start, nnz.end)
  if (nnz.end >= nnz.start) {
    d <- .AteraReadArray(con, zidx, "X/data", row.range = row.range)
    i <- .AteraReadArray(con, zidx, "X/indices", row.range = row.range)
  } else {
    d <- numeric(0)
    i <- numeric(0)
  }
  blk <- new(
    Class = "dgRMatrix",
    j = as.integer(i),
    p = as.integer(x.indptr[sr1:(sr2 + 1L)] - x.indptr[sr1]),
    x = as.double(d),
    Dim = c(sr2 - sr1 + 1L, length(cell.ids))
  )
  blk <- as(blk, "CsparseMatrix")
  rownames(blk) <- var$feature_name[sr1:sr2]
  colnames(blk) <- cell.ids
  blk
}


#' Build (and, when \code{bpcells.dir} is set, cache) one feature type's
#' counts matrix, in bounded-memory row batches (see
#' \code{.AteraNnzRowBatches}) rather than decoding the whole
#' \code{r1:r2}/\code{X/data} range at once -- the latter needs tens of GB of
#' RAM for a multi-billion-entry feature type (eg a whole-transcriptome
#' panel's "Gene Expression" rows), which doesn't fit on commodity machines.
#'
#' Each batch is decoded, (when caching) converted to a \code{BPCells}
#' \code{uint32_t} matrix and written to its own small temporary on-disk
#' directory, and then discarded from memory; batches are only ever
#' recombined (\code{rbind}) as cheap, lazy on-disk/\code{IterableMatrix}
#' references, and that combined reference is written to \code{cache.path}
#' (the real, permanent cache directory) \emph{before} the temporary
#' per-batch directories are cleaned up -- \code{BPCells::write_matrix_dir}'s
#' own chunked iteration streams through that final write without
#' re-materializing everything at once. Without \code{bpcells.dir}, batches
#' are instead recombined in-memory, so peak memory is still bounded by the
#' full matrix's size (an in-memory result is, by definition, not scalable
#' beyond available RAM).
#'
#' @return A \link[Matrix:dgCMatrix-class]{sparse matrix}, or (when
#' \code{bpcells.dir} is set) a \code{BPCells} \code{IterableMatrix} opened
#' from \code{cache.path}
#'
#' @keywords internal
#' @noRd
.AteraBuildFeatureTypeMatrix <- function(
  con,
  zidx,
  x.indptr,
  r1, r2,
  var,
  cell.ids,
  bpcells.dir,
  cache.path,
  nnz.budget
) {
  row.batches <- .AteraNnzRowBatches(x.indptr, r1, r2, nnz.budget)
  use.bpcells <- !is.null(bpcells.dir)

  if (!use.bpcells) {
    parts <- lapply(row.batches, function(b) {
      .AteraReadRowBlockMatrix(con, zidx, x.indptr, b[1L], b[2L], var, cell.ids)
    })
    if (length(parts) == 1L) {
      return(parts[[1L]])
    }
    return(do.call(rbind, parts))
  }

  .CheckBPCellsDeps()
  staging.dir <- file.path(
    bpcells.dir,
    paste0(".tmp_", .AteraSanitizeName(basename(tempfile())))
  )
  dir.create(staging.dir, recursive = TRUE)
  on.exit(unlink(staging.dir, recursive = TRUE), add = TRUE)

  tmp.dirs <- vapply(seq_along(row.batches), function(k) {
    b <- row.batches[[k]]
    blk <- .AteraReadRowBlockMatrix(
      con = con,
      zidx = zidx,
      x.indptr = x.indptr,
      sr1 = b[1L],
      sr2 = b[2L],
      var = var,
      cell.ids = cell.ids
    )
    blk <- BPCells::convert_matrix_type(
      methods::as(blk, "IterableMatrix"),
      type = "uint32_t"
    )
    tmp.dir <- file.path(staging.dir, k)
    BPCells::write_matrix_dir(mat = blk, dir = tmp.dir)
    tmp.dir
  }, character(1L))

  part.mats <- lapply(tmp.dirs, BPCells::open_matrix_dir)
  combined <- if (length(part.mats) == 1L) {
    part.mats[[1L]]
  } else {
    do.call(rbind, part.mats)
  }
  BPCells::write_matrix_dir(mat = combined, dir = cache.path)
  BPCells::open_matrix_dir(dir = cache.path)
}

#' Split a contiguous feature row range \code{r1:r2} into smaller row
#' sub-ranges, each covering no more than \code{nnz.budget} non-zero matrix
#' entries (per the running element counts in \code{x.indptr}), so that
#' \code{.AteraReadCountsMatrix} can decode/build one bounded-size matrix
#' chunk at a time instead of materializing an entire (potentially
#' multi-billion-entry) feature type's worth of \code{X/data}/\code{X/indices}
#' in memory at once. A single row whose own nnz already exceeds
#' \code{nnz.budget} still gets its own (over-budget) batch, since rows can't
#' be split further.
#'
#' @return A list of length-2 integer vectors \code{c(start, end)}, each a
#' 1-based, inclusive row sub-range of \code{r1:r2}
#'
#' @keywords internal
#' @noRd
.AteraNnzRowBatches <- function(x.indptr, r1, r2, nnz.budget) {
  batches <- list()
  batch.start <- r1
  base <- x.indptr[r1]
  for (i in r1:r2) {
    if (x.indptr[i + 1L] - base >= nnz.budget) {
      batches[[length(batches) + 1L]] <- c(batch.start, i)
      batch.start <- i + 1L
      base <- x.indptr[i + 1L]
    }
  }
  if (batch.start <= r2) {
    batches[[length(batches) + 1L]] <- c(batch.start, r2)
  }
  batches
}

#' Format a decoded numeric id as a string without falling back to
#' scientific notation, so ids remain usable as matrix/data frame join keys
#'
#' @keywords internal
#' @noRd
.AteraFormatId <- function(ids) {
  formatted <- sprintf(fmt = "%.0f", ids)
  formatted[is.na(ids)] <- NA
  formatted
}

#' Signal that a zip entry uses a compression method other than
#' \dQuote{Stored}, which the Atera zarr.zip readers do not support
#'
#' @keywords internal
#' @noRd
.AteraStopNotStored <- function() {
  stop(
    "Atera zarr.zip entries are expected to be stored (uncompressed by zip); ",
    "found a deflated entry",
    call. = FALSE
  )
}

#' Index the entries of a zip file as a name -> (local header offset,
#' compressed size) map, without extracting anything to disk
#'
#' The central directory is parsed by \code{zip::zip_list()}; its C
#' implementation is roughly an order of magnitude faster than walking the
#' directory byte by byte in R (measured on a 45 GB Atera bundle: 0.38 s vs
#' 3.7 s for a 118k-entry \code{transcripts.zarr.zip}, with identical
#' results). \code{offset} is the offset of the entry's \emph{local file
#' header}, so \code{\link{.AteraReadEntryRaw}} can seek straight to the
#' data (see \code{\link{.AteraLocalDataOffset}}).
#'
#' Atera zarr.zip archives always store entries uncompressed (zip method
#' \dQuote{Stored}); the zarr/Blosc layer does all the compression. That
#' invariant is enforced in \code{\link{.AteraLocalDataOffset}} when an entry
#' is read, since \pkg{zip} >= 3.0 no longer reports the per-entry method
#' from \code{zip_list()}.
#'
#' @importFrom zip zip_list
#' @keywords internal
#' @noRd
.AteraZipIndex <- function(zip.file) {
  entries <- zip_list(zip.file)
  encryption <- entries[["encryption"]]
  if (!is.null(encryption) && any(encryption != "none")) {
    stop("Atera zarr.zip entries must not be encrypted", call. = FALSE)
  }
  # `compression_type` was dropped in zip 3.0; the method is checked per
  # entry in .AteraLocalDataOffset() instead
  method <- entries[["compression_type"]]
  if (!is.null(method) && any(method != "Stored")) {
    .AteraStopNotStored()
  }
  names.out <- entries[["filename"]]
  list(
    name = names.out,
    offset = as.double(entries[["offset"]]),
    size = as.double(entries[["compressed_size"]]),
    lookup = as.list(setNames(seq_along(names.out), names.out))
  )
}

#' Read an AnnData-style categorical column (a subgroup containing
#' \code{categories} and \code{codes} arrays) into an R factor
#'
#' @keywords internal
#' @noRd
.AteraReadCategorical <- function(con, zidx, group.path) {
  cat.group <- paste0(group.path, "/categories")
  code.group <- paste0(group.path, "/codes")
  cat.meta <- .AteraReadJSON(con, zidx, name = paste0(cat.group, "/.zarray"))
  categories <- if (identical(cat.meta$dtype, "|O")) {
    .AteraReadStringArray(con, zidx, cat.group)
  } else {
    .AteraReadArray(con, zidx, cat.group)
  }
  codes <- .AteraReadArray(con, zidx, code.group)
  values <- rep_len(NA_character_, length(codes))
  keep <- codes >= 0
  values[keep] <- categories[codes[keep] + 1L]
  factor(values, levels = categories)
}

#' R storage mode that a given zarr dtype string decodes to via
#' \code{blosc::blosc_decompress}, used to pre-allocate output vectors
#' without needing to decompress a chunk first. Note \code{<u4}/\code{<i8}/
#' \code{<u8} all decode to \code{double}, since R has no native type wide
#' enough to hold their full range losslessly.
#'
#' @keywords internal
#' @noRd
.AteraDtypeRType <- function(dtype) {
  switch(
    EXPR = dtype,
    "|i1" = ,
    "|u1" = ,
    "<i2" = ,
    "<u2" = ,
    "<i4" = "integer",
    "<u4" = ,
    "<i8" = ,
    "<u8" = ,
    "<f2" = ,
    "<f4" = ,
    "<f8" = "double",
    "|b1" = "logical",
    stop("Unsupported zarr dtype: ", dtype, call. = FALSE)
  )
}

#' Read a zarr v2 array (1-D or 2-D), stored inside a zip archive, directly
#' into memory with no disk extraction. \code{row.range} (1-based,
#' inclusive \code{c(start, end)}) restricts which rows (first dimension)
#' are decoded and returned; only chunks overlapping that range are
#' read/decompressed, which is what makes gene-restricted transcript reads
#' cheap. Missing chunks (sparse zarr arrays) are filled with the array's
#' \code{fill_value}. Set \code{parallel = FALSE} inside tile workers to
#' decode chunks sequentially without launching nested futures.
#'
#' @importFrom future.apply future_lapply future_mapply
#' @importFrom rlang %||%
#' @keywords internal
#' @noRd
.AteraReadArray <- function(
  con,
  zidx,
  array.path,
  row.range = NULL,
  parallel = TRUE
) {
  apply.chunks <- if (parallel) future_lapply else lapply
  meta <- .AteraReadJSON(con, zidx, paste0(array.path, "/.zarray"))
  shape <- meta$shape
  # Coerced to double (chunk sizes parse as plain R integers, unlike `shape`,
  # which jsonlite already widens to double once it exceeds 32-bit range):
  # chunk-index * chunk-size products below can exceed 32-bit range for large
  # arrays (eg a multi-billion-element sparse matrix's X/data), and R's
  # native integer arithmetic silently overflows to NA rather than promoting
  # to double, so at least one operand of every such product must be double
  chunks <- as.double(meta$chunks)
  dtype <- meta$dtype
  order <- meta$order %||% "C"
  sep <- meta$dimension_separator %||% "."
  fill.value <- meta$fill_value %||% 0
  ndim <- length(shape)

  if (ndim == 0L) {
    raw.chunk <- .AteraReadEntryRaw(con, zidx, paste0(array.path, "/0"))
    return(.AteraDecodeChunk(raw.chunk, dtype, 1L, fill.value))
  }

  # Read chunk bytes sequentially through `con` so workers never share or
  # serialize an open connection. Parallel decoding only touches the
  # in-memory raw vectors.
  if (ndim == 1L) {
    n <- shape[1L]
    csize <- chunks[1L]
    row.range <- row.range %||% c(1L, n)
    start <- row.range[1L]
    end <- row.range[2L]
    c.first <- (start - 1L) %/% csize
    c.last <- (end - 1L) %/% csize
    chunk.idx <- c.first:c.last
    raw.chunks <- lapply(chunk.idx, function(ci) {
      .AteraReadEntryRaw(con, zidx, paste0(array.path, "/", ci))
    })
    actual.ns <- vapply(
      chunk.idx,
      FUN = function(ci) min(csize, n - ci * csize),
      FUN.VALUE = numeric(1L)
    )
    mapply.chunks <- if (parallel) future_mapply else mapply
    decoded <- mapply.chunks(
      FUN = .AteraDecodeChunk,
      raw = raw.chunks,
      n = actual.ns,
      MoreArgs = list(dtype = dtype, fill.value = fill.value),
      SIMPLIFY = FALSE,
      USE.NAMES = FALSE
    )
    out <- vector(mode = .AteraDtypeRType(dtype), length = end - start + 1L)
    for (k in seq_along(chunk.idx)) {
      ci <- chunk.idx[k]
      row0 <- ci * csize + 1L
      actual.n <- actual.ns[k]
      vals <- decoded[[k]]
      lo <- max(start, row0)
      hi <- min(end, row0 + actual.n - 1L)
      if (lo > hi) {
        next
      }
      in_idx <- (lo - row0 + 1L):(hi - row0 + 1L)
      out_idx <- (lo - start + 1L):(hi - start + 1L)
      out[out_idx] <- vals[in_idx]
    }
    return(out)
  }

  if (ndim == 2L) {
    nrow <- shape[1L]
    ncol <- shape[2L]
    crow <- chunks[1L]
    ccol <- chunks[2L]
    row.range <- row.range %||% c(1L, nrow)
    start <- row.range[1L]
    end <- row.range[2L]
    n.chunk.cols <- ceiling(ncol / ccol)
    c.first <- (start - 1L) %/% crow
    c.last <- (end - 1L) %/% crow

    jobs <- list()
    for (ri in c.first:c.last) {
      row0 <- ri * crow + 1L
      actual.nrow <- min(crow, nrow - ri * crow)
      lo <- max(start, row0)
      hi <- min(end, row0 + actual.nrow - 1L)
      if (lo > hi) next
      for (ci in seq_len(n.chunk.cols) - 1L) {
        col0 <- ci * ccol + 1L
        actual.ncol <- min(ccol, ncol - ci * ccol)
        key <- paste0(array.path, "/", ri, sep, ci)
        raw.chunk <- .AteraReadEntryRaw(con, zidx, key)
        jobs[[length(jobs) + 1L]] <- list(
          raw = raw.chunk,
          ncol = actual.ncol,
          row0 = row0, col0 = col0, lo = lo, hi = hi
        )
      }
    }

    # Since Zarr v2 edge chunks retain the full stored dimensions,
    # reshape before slicing to keep padding from shifting values
    # between rows or columns
    decoded <- apply.chunks(jobs, function(job) {
      .AteraDecodeChunk(job$raw, dtype, crow * ccol, fill.value)
    })

    out <- matrix(
      vector(mode = .AteraDtypeRType(dtype), length = 1L),
      nrow = end - start + 1L,
      ncol = ncol
    )
    for (k in seq_along(jobs)) {
      job <- jobs[[k]]
      vals <- decoded[[k]]
      chunk.mat <- if (identical(order, "F")) {
        matrix(vals, nrow = crow, ncol = ccol)
      } else {
        matrix(vals, nrow = crow, ncol = ccol, byrow = TRUE)
      }
      out_row <- (job$lo - start + 1L):(job$hi - start + 1L)
      out_col <- job$col0:(job$col0 + job$ncol - 1L)
      in_row <- (job$lo - job$row0 + 1L):(job$hi - job$row0 + 1L)
      in_col <- seq_len(job$ncol)
      out[out_row, out_col] <- chunk.mat[in_row, in_col, drop = FALSE]
    }
    return(out)
  }

  stop("Unsupported array rank: ", ndim, call. = FALSE)
}

#' Read a \code{|O} (vlen-utf8) 1-D string array, chunk by chunk
#'
#' @keywords internal
#' @noRd
.AteraReadStringArray <- function(con, zidx, array.path) {
  meta <- .AteraReadJSON(con, zidx, paste0(array.path, "/.zarray"))
  n <- meta$shape[1L]
  csize <- meta$chunks[1L]
  n.chunks <- ceiling(n / csize)
  parts <- vector("list", n.chunks)
  for (ci in seq_len(n.chunks) - 1L) {
    key <- paste0(array.path, "/", ci)
    raw.chunk <- .AteraReadEntryRaw(con, zidx, key)
    dec <- blosc::blosc_decompress(raw.chunk)
    parts[[ci + 1L]] <- .AteraDecodeVlenUtf8(dec)
  }
  unlist(parts, use.names = FALSE)
}

#' Decode one already-Blosc-compressed chunk's raw bytes into a typed R
#' vector, using the exact zarr dtype string from \code{.zarray} (eg
#' \code{"<i4"}, \code{"<u4"}, \code{"<f4"}, \code{"|b1"}) so that
#' \code{blosc}'s self-describing frame header drives decompression
#'
#' @keywords internal
#' @noRd
.AteraDecodeChunk <- function(raw, dtype, n, fill.value = 0) {
  if (is.null(raw)) {
    return(rep(fill.value, n))
  }
  vals <- blosc::blosc_decompress(raw, dtype = dtype)
  vals[seq_len(n)]
}

#' Read one zip entry's raw bytes directly into memory (no disk
#' extraction). \code{zidx} is a \code{.AteraZipIndex()} result; \code{con}
#' is an open \code{file(zip.file, "rb")} connection. Returns \code{NULL}
#' if the entry isn't present (eg a missing/all-fill-value zarr chunk).
#'
#' @keywords internal
#' @noRd
.AteraReadEntryRaw <- function(con, zidx, name) {
  i <- zidx$lookup[[name]]
  if (is.null(i)) {
    return(NULL)
  }
  data.offset <- .AteraLocalDataOffset(con, zidx$offset[i])
  seek(con, where = data.offset, origin = "start")
  readBin(con, what = "raw", n = zidx$size[i])
}

#' Given a local file header offset (from the central directory), compute
#' the byte offset where the entry's raw data actually begins (skipping the
#' fixed 30-byte local header plus its variable name/extra fields). Also
#' enforces the \dQuote{Stored} invariant that the Atera readers rely on:
#' the entry's compression method lives in this same header, so checking it
#' here costs nothing extra
#'
#' @keywords internal
#' @noRd
.AteraLocalDataOffset <- function(con, local.header.offset) {
  seek(con, where = local.header.offset, origin = "start")
  hdr <- readBin(con, what = "raw", n = 30L)
  if (.AteraLeU16(hdr, 9L) != 0L) {
    .AteraStopNotStored()
  }
  fname.len <- .AteraLeU16(hdr, 27L)
  extra.len <- .AteraLeU16(hdr, 29L)
  local.header.offset + 30L + fname.len + extra.len
}

#' @keywords internal
#' @noRd
.AteraReadJSON <- function(con, zidx, name) {
  raw <- .AteraReadEntryRaw(con, zidx, name)
  if (is.null(raw)) {
    return(NULL)
  }
  jsonlite::fromJSON(rawToChar(raw), simplifyVector = TRUE)
}



#' Enumerate the direct child entries (arrays or categorical subgroups) of
#' a zarr group from an already-parsed zip index, without any additional
#' I/O
#'
#' @keywords internal
#' @noRd
.AteraGroupEntries <- function(zidx, group.path) {
  prefix <- paste0(group.path, "/")
  matches <- zidx$name[startsWith(zidx$name, prefix)]
  rest <- substring(matches, nchar(prefix) + 1L)
  first.seg <- sub("/.*$", "", rest)
  setdiff(unique(first.seg), c(".zgroup", ".zattrs", ".zarray"))
}

#' Read a flat AnnData-style zarr group (eg \code{obs}/\code{var}) into a
#' data frame; plain columns are zarr arrays (string arrays use the
#' vlen-utf8 filter), categorical columns are subgroups containing
#' \code{categories} and \code{codes} arrays
#'
#' @keywords internal
#' @noRd
.AteraReadFlatGroup <- function(con, zidx, group.path, columns = NULL) {
  entries <- .AteraGroupEntries(zidx, group.path)
  if (!is.null(x = columns)) {
    entries <- intersect(x = entries, y = columns)
  }
  cols <- list()
  for (e in entries) {
    epath <- paste0(group.path, "/", e)
    if (!is.null(zidx$lookup[[paste0(epath, "/.zarray")]])) {
      meta <- .AteraReadJSON(con, zidx, paste0(epath, "/.zarray"))
      cols[[e]] <- if (identical(meta$dtype, "|O")) {
        .AteraReadStringArray(con, zidx, epath)
      } else {
        .AteraReadArray(con, zidx, epath)
      }
    } else if (!is.null(zidx$lookup[[paste0(epath, "/categories/.zarray")]])) {
      cols[[e]] <- .AteraReadCategorical(con, zidx, epath)
    }
  }
  as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Decode a numcodecs VLenUTF8-filtered, already-Blosc-decompressed byte
#' buffer into a character vector: a \code{u32} count \code{N}, followed by
#' \code{N} \code{(u32 len, len raw utf8 bytes)} records, with no padding
#'
#' @keywords internal
#' @noRd
.AteraDecodeVlenUtf8 <- function(raw.bytes) {
  n <- .AteraLeU32(raw.bytes, 1L)
  strs <- character(n)
  pos <- 5L
  for (i in seq_len(n)) {
    len <- .AteraLeU32(raw.bytes, pos)
    pos <- pos + 4L
    strs[i] <- rawToChar(raw.bytes[pos:(pos + len - 1L)])
    pos <- pos + len
  }
  strs
}

#' @keywords internal
#' @noRd
.AteraLeU16 <- function(raw, pos) {
  as.integer(raw[pos]) + as.integer(raw[pos + 1L]) * 256L
}

#' Widen a little-endian 4-byte field to a double, avoiding 32-bit signed
#' integer overflow (zip offsets/sizes routinely exceed 2^31)
#'
#' @keywords internal
#' @noRd
.AteraLeU32 <- function(raw, pos) {
  b <- as.integer(raw[pos:(pos + 3L)])
  b[1] + b[2] * 256L + b[3] * 65536L + b[4] * 16777216L
}

#' @keywords internal
#' @noRd
.AteraLeU64 <- function(raw, pos) {
  b <- as.integer(raw[pos:(pos + 7L)])
  lo <- b[1] + b[2] * 256 + b[3] * 65536 + b[4] * 16777216
  hi <- b[5] + b[6] * 256 + b[7] * 65536 + b[8] * 16777216
  lo + hi * 4294967296
}

#' Check that the \code{RBioFormats} package is installed; only called when
#' a morphology image is actually requested. The morphology OME-TIFFs are
#' pyramidal and JPEG2000-compressed, which the base \code{tiff} package
#' cannot reliably decode (it reports an "unknown" compression type and
#' cannot enumerate pyramid levels); \code{RBioFormats} wraps the Bio-Formats
#' Java library, which handles them correctly.
#'
#' @keywords internal
#' @noRd
.AteraCheckMorphologyDeps <- function() {
  options(timeout = 100000)
  if (requireNamespace("RBioFormats", quietly = TRUE)) {
    return(invisible())
  }
  stop(
    "Reading Atera morphology images requires the 'RBioFormats' package. ",
    "Install it with BiocManager::install('RBioFormats')",
    call. = FALSE
  )
}

#' Build a cheap, reusable handle onto a channel's Atera morphology
#' OME-TIFF: resolves the matching file, its real-data channel index, and
#' per-resolution-level pixel dimensions/pixel size up front, but reads no
#' pixel data. Used to defer the expensive part (decoding image tiles) until
#' a specific region is actually requested via
#' \code{.AteraReadMorphologyRegion}, the same handle/fetch split already
#' used for transcripts by \code{.AteraMoleculesHandle}/
#' \code{.AteraFetchMolecules}.
#'
#' @keywords internal
#' @noRd
.AteraMorphologyHandle <- function(data.dir, channel = "dapi") {
  .AteraCheckMorphologyDeps()

  files <- .AteraMorphologyFiles(data.dir)
  names(files) <- vapply(files, .AteraMorphologyChannelName, character(1L))

  file <- if (is.numeric(channel)) {
    indices <- vapply(files, .AteraMorphologyChannelIndex, integer(1L))
    hits <- files[indices == as.integer(channel)]
    if (!length(hits)) {
      stop(
        "No morphology image found for channel index ", channel,
        call. = FALSE
      )
    }
    hits[[1]]
  } else {
    hits <- names(files)[grepl(channel, names(files), ignore.case = TRUE)]
    if (!length(hits)) {
      stop(
        "No morphology image found matching channel '", channel,
        "'; available channels: ", paste(names(files), collapse = ", "),
        call. = FALSE
      )
    }
    files[[hits[1]]]
  }

  md <- RBioFormats::read.metadata(file)
  n.levels <- RBioFormats::seriesCount(md)
  cm <- RBioFormats::coreMetadata(md)
  # RBioFormats::coreMetadata() unwraps its usual per-series list and returns
  # a single series' metadata directly when there's only one series (eg a
  # non-pyramidal image with no resolution levels), so it must be re-wrapped
  # to keep the one-element-per-level shape `dims` below expects
  if (n.levels == 1L) {
    cm <- list(cm)
  }
  dims <- lapply(cm, function(x) c(x = x$sizeX, y = x$sizeY))

  specs.file <- file.path(data.dir, "experiment.spatial")
  pixel.size.full <- NA_real_
  if (file.exists(specs.file) && requireNamespace("jsonlite", quietly = TRUE)) {
    pixel.size.full <- jsonlite::read_json(specs.file)$pixel_size
  }

  structure(
    list(
      file = file,
      channel = .AteraMorphologyChannelName(file),
      channel.index = .AteraMorphologyChannelIndex(file),
      n.resolutions = n.levels,
      dim = dims,
      pixel.size.full = pixel.size.full
    ),
    class = "AteraMorphologyHandle"
  )
}


#' Parse the channel name out of a \dQuote{chNNNN_<name>.ome.tif} morphology
#' image filename
#'
#' @keywords internal
#' @noRd
.AteraMorphologyChannelName <- function(filename) {
  filename <- basename(filename)
  m <- regmatches(
    filename,
    regexec("^ch\\d+_(.+)\\.ome\\.tif+$", filename)
  )[[1]]
  if (length(m) == 2) {
    return(m[2])
  }
  stop(
    "Expected a morphology image filename ",
    "of the form 'chNNNN_<name>.ome.tif', ",
    "found ", filename
  )
}

#' Parse the 0-based channel index out of a \dQuote{chNNNN_<name>.ome.tif}
#' morphology image filename. Each file is itself a multi-page OME-TIFF
#' containing every channel of the panel, but only the page at this index
#' holds that channel's real image data (the rest are placeholders) -- see
#' \code{.AteraReadMorphologyImage}
#'
#' @keywords internal
#' @noRd
.AteraMorphologyChannelIndex <- function(filename) {
  filename <- basename(filename)
  m <- regmatches(
    filename,
    regexec("^ch(\\d+)_.+\\.ome\\.tif+$", filename)
  )[[1]]
  if (length(m) == 2) {
    return(as.integer(m[2]))
  }
  stop(
    "Expected a morphology image filename ",
    "of the form 'chNNNN_<name>.ome.tif', ",
    "found ", filename
  )
}

#' List the per-channel morphology OME-TIFF files in a
#' \dQuote{morphology_2d}/\dQuote{morphology_3d} directory, excluding macOS
#' resource-fork files (\code{._*})
#'
#' @keywords internal
#' @noRd
.AteraMorphologyFiles <- function(data.dir, three.d = FALSE) {
  morph.name <- if (isTRUE(three.d)) "morphology_3d" else "morphology_2d"
  dir <- file.path(data.dir, morph.name)
  if (!dir.exists(dir)) {
    stop("No ", basename(dir), " directory found at ", dir, call. = FALSE)
  }
  files <- list.files(dir, pattern = "\\.ome\\.tif+$", full.names = TRUE)
  files <- files[!grepl("^\\._", basename(files))]
  if (!length(files)) {
    stop("No morphology OME-TIFF files found in ", dir, call. = FALSE)
  }
  files
}


#' Fetch transcript molecule coordinates from an \code{.AteraMoleculesHandle}
#' for \code{genes} (or all genes, if \code{NULL}), reading only the
#' (gene-sorted, contiguous) chunks needed for the requested genes out of
#' each grid tile
#'
#' A gene's rows are typically spread across most of a bundle's grid tiles
#' (eg ~85-88 of 102 for genes checked on a real whole-transcriptome bundle);
#' each tile's read is independent, so this is parallelized across tiles
#' rather than reading them one at a time according to the active future plan.
#' Each worker opens its own connection so file positions remain independent
#' across processes.
#' Array reads within a tile run sequentially to avoid nested parallelism.
#' With \code{codewords = TRUE}, read codeword identities for the requested
#' genes instead of quality scores and label each codeword separately.
#'
#' @importFrom future.apply future_lapply
#' @keywords internal
#' @noRd
.AteraFetchMolecules <- function(handle, genes = NULL, codewords = FALSE) {
  if (codewords && is.null(genes)) {
    genes <- handle$gene.names
  }
  tile.dfs <- future_lapply(
    X = handle$tiles,
    FUN = .read.tile,
    genes = genes,
    codewords = codewords
  )
  df <- as.data.frame(data.table::rbindlist(tile.dfs))
  if (nrow(df) == 0L) {
    return(data.frame(x = numeric(0), y = numeric(0), gene = character(0)))
  }
  keep <- !is.na(df$gene)
  if (!codewords && !is.null(handle$mols.qv.threshold)) {
    keep <- keep & df$qv >= handle$mols.qv.threshold
  }
  df <- df[keep, , drop = FALSE]
  df$qv <- NULL
  df
}

.read.tile <- function(tile, handle, genes = NULL, codewords = FALSE) {
  con <- file(handle$zip.file, "rb")
  on.exit(close(con))
  gene_offset <- tile$gene_offset
  if (is.null(genes)) {
    location <- .AteraReadArray(
      con = con,
      zidx = handle$zidx,
      array.path = paste0(tile$dir, "/location"),
      parallel = FALSE
    )
    quality_score <- .AteraReadArray(
      con = con,
      zidx = handle$zidx,
      array.path = paste0(tile$dir, "/quality_score"),
      parallel = FALSE
    )
    gene.idx <- rep(
      seq_len(nrow(gene_offset)),
      gene_offset[, 2] - gene_offset[, 1]
    )
    return(data.frame(
      x = location[, 1],
      y = location[, 2],
      gene = handle$gene.names[gene.idx],
      qv = as.vector(quality_score)
    ))
  }
  gene.rows <- match(genes, handle$gene.names, nomatch = 0L)
  selected <- gene.rows != 0 &
    (gene_offset[gene.rows, 2] - gene_offset[gene.rows, 1]) > 0
  gene.rows <- gene.rows[selected]
  if (length(gene.rows) == 0) {
    return(NULL)
  }
  gene.dfs <- lapply(gene.rows, function(g) {
    rows <- c(gene_offset[g, 1] + 1L, gene_offset[g, 2])
    loc <- .AteraReadArray(
      con = con,
      zidx = handle$zidx,
      array.path = paste0(tile$dir, "/location"),
      row.range = rows,
      parallel = FALSE
    )
    if (codewords) {
      cw <- .AteraReadArray(
        con = con,
        zidx = handle$zidx,
        array.path = paste0(tile$dir, "/codeword_identity"),
        row.range = rows,
        parallel = FALSE
      )
      return(data.frame(
        x = loc[, 1],
        y = loc[, 2],
        gene = paste0(handle$gene.names[g], "_codeword_", cw)
      ))
    }
    qv <- .AteraReadArray(
      con = con,
      zidx = handle$zidx,
      array.path = paste0(tile$dir, "/quality_score"),
      row.range = rows,
      parallel = FALSE
    )
    data.frame(
      x = loc[, 1],
      y = loc[, 2],
      gene = handle$gene.names[g],
      qv = as.vector(qv)
    )
  })
  data.table::rbindlist(gene.dfs)
}


#' Build a cheap, reusable handle onto a \code{transcripts.zarr.zip}: parses
#' the zip's central directory and each grid tile's (tiny) \code{gene_offset}
#' index up front, but reads no \code{location}/\code{quality_score} data.
#' Used to defer the expensive part of transcript loading (decoding
#' \code{location}/\code{quality_score} chunks) until specific genes are
#' actually requested, so \code{molecule.coordinates = TRUE} doesn't have to
#' materialize the full transcript table just to be usable later.
#'
#' @keywords internal
#' @noRd
.AteraMoleculesHandle <- function(data.dir, mols.qv.threshold = 20) {
  zip.file <- file.path(data.dir, "transcripts.zarr.zip")
  zidx <- .AteraZipIndex(zip.file)
  con <- file(zip.file, "rb")
  on.exit(close(con))

  attrs <- .AteraReadJSON(con, zidx, ".zattrs")
  gene.names <- unlist(attrs$gene_names)

  grid.entries <- grep("^grid/[^/.]", zidx$name, value = TRUE)
  tile.dirs <- unique(vapply(
    strsplit(grid.entries, "/"),
    function(p) paste(p[1:2], collapse = "/"),
    character(1)
  ))
  tiles <- lapply(tile.dirs, function(tile.dir) {
    list(
      dir = tile.dir,
      gene_offset = .AteraReadArray(con, zidx, paste0(tile.dir, "/gene_offset"))
    )
  })

  structure(
    list(
      zip.file = zip.file,
      zidx = zidx,
      gene.names = gene.names,
      tiles = tiles,
      mols.qv.threshold = mols.qv.threshold
    ),
    class = "AteraMoleculesHandle"
  )
}


#' Read a single channel plane of an Atera morphology image, optionally
#' cropped to \code{region} (a list with \code{x}/\code{y} elements, each a
#' length-2 micron range; \code{NULL}, the default, reads the whole plane).
#' A thin convenience wrapper around \code{.AteraMorphologyHandle} +
#' \code{.AteraReadMorphologyRegion} for the common one-shot case (see those
#' for details/return value).
#'
#' @keywords internal
#' @noRd
.AteraReadMorphologyImage <- function(
  data.dir,
  channel = "dapi",
  resolution = NULL,
  region = NULL
) {
  handle <- .AteraMorphologyHandle(data.dir = data.dir, channel = channel)
  level <- resolution %||% handle$n.resolutions
  downsample <- 2^(level - 1L)
  pixel.size <- NA_real_
  if (!is.na(handle$pixel.size.full)) {
    pixel.size <- handle$pixel.size.full * downsample
  }

  px.region <- .AteraMorphologyRegionToPixels(handle, level, region, pixel.size)
  .AteraReadMorphologyRegion(
    handle,
    resolution = level,
    x.range = px.region$x,
    y.range = px.region$y
  )
}

#' Convert a \code{region} (a list with optional \code{x}/\code{y} elements,
#' each a length-2 micron range) into 1-based pixel index ranges at a given
#' \code{.AteraMorphologyHandle}'s resolution \code{level}, clamped to the
#' plane's extent on that axis. A missing/\code{NULL} \code{region}, or a
#' missing \code{x}/\code{y} element, reads the whole plane along that axis.
#'
#' @keywords internal
#' @noRd
.AteraMorphologyRegionToPixels <- function(handle, level, region, pixel.size) {
  d <- handle$dim[[level]]
  list(
    x = .to.pixels(region$x, d["x"], pixel.size),
    y = .to.pixels(region$y, d["y"], pixel.size)
  )
}

.to.pixels <- function(um.range, size, pixel.size) {
  if (is.null(um.range)) {
    return(NULL)
  }
  if (is.na(pixel.size)) {
    stop(
      "Cannot convert 'morphology.region' from microns to pixels: ",
      "pixel size unavailable (no 'experiment.spatial' file found)",
      call. = FALSE
    )
  }
  px <- round(um.range / pixel.size) + 1L
  px <- pmax(1L, pmin(size, px))
  px[1]:px[2]
}

#' Read a (optionally cropped) single channel plane from an
#' \code{.AteraMorphologyHandle} at a given pyramid resolution level, by
#' default the lowest-resolution (smallest) level, which is normally all
#' that is needed for overview plots.
#'
#' \code{x.range}/\code{y.range} (1-based pixel indices at \code{resolution})
#' restrict the read to a rectangular window via
#' \code{RBioFormats::read.image}'s \code{subset} argument, which decodes
#' only the on-disk tiles overlapping that window rather than materializing
#' the whole plane -- needed because a full-resolution plane of these
#' whole-slide images can be tens of thousands of pixels per side (large
#' enough that reading it whole can exceed available Java heap memory).
#' Resolution levels are exposed by \code{RBioFormats} as separate
#' \dQuote{series} (\code{resolution} argument) of a single real image
#' series (\code{series = 1}), not as true multi-series data.
#'
#' @return A list with elements \code{image} (a numeric matrix, indexed
#' \verb{[x, y]} in the same top-left-origin pixel convention as the OME-TIFF
#' and, after scaling by \code{pixel.size} and offsetting by \code{origin},
#' the same convention as \code{ReadAtera}'s \code{centroids}/\code{microns}
#' micron coordinates -- no axis flip is needed), \code{channel} (the
#' matched channel name), \code{resolution} (the pyramid level read, 1 =
#' full resolution), \code{n.resolutions} (the number of pyramid levels
#' available), \code{pixel.size} (microns per pixel of \code{image}, i.e.
#' already scaled for the resolution level read; \code{NA} if
#' \code{experiment.spatial} could not be read), and \code{origin} (the
#' micron coordinates, \code{c(x=, y=)}, of \code{image}'s \verb{[1, 1]}
#' pixel -- \code{c(x=0, y=0)} unless \code{x.range}/\code{y.range} crop out
#' the top-left corner of the full plane)
#'
#' @keywords internal
#' @noRd
.AteraReadMorphologyRegion <- function(
  handle,
  resolution = NULL,
  x.range = NULL,
  y.range = NULL
) {
  level <- resolution %||% handle$n.resolutions
  d <- handle$dim[[level]]
  downsample <- 2^(level - 1L)
  pixel.size <- NA_real_
  if (!is.na(handle$pixel.size.full)) {
    pixel.size <- handle$pixel.size.full * downsample
  }

  x.range <- x.range %||% seq_len(d["x"])
  y.range <- y.range %||% seq_len(d["y"])

  img <- RBioFormats::read.image(
    handle$file,
    series = 1L,
    resolution = level,
    normalize = FALSE,
    subset = list(x = x.range, y = y.range, c = handle$channel.index + 1L)
  )
  ## requesting a single channel via 'subset' already drops the channel
  ## dimension (2D result); only index it away if it's still present (3D)
  if (length(dim(img)) == 3L) {
    img <- img[, , 1L]
  }

  list(
    image = img,
    channel = handle$channel,
    resolution = level,
    n.resolutions = handle$n.resolutions,
    pixel.size = pixel.size,
    origin = c(x = (x.range[1] - 1L), y = (y.range[1] - 1L)) * pixel.size
  )
}
