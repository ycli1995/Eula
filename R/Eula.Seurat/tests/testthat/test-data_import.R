# Fixture: `testdata/10x_mex` is a simulated v3 (Cell Ranger >= 3) MEX
# directory holding 12 features x 8 cells:
#
#   * features.tsv.gz: 3 columns (ENSG id, symbol, "Gene Expression"), with
#     "GeneB" and "GeneC" each used twice so make.unique() has work to do
#   * barcodes.tsv.gz: 1 column of 16 bp barcodes with a "-1" suffix
#   * matrix.mtx.gz: entry (i, j) is `i + 10 * j` whenever `i + j` is a
#     multiple of 3, i.e. 32 non-zeros
#
# Every other MEX layout the loader has to cope with -- pre-v3, multi-type,
# NA or duplicated feature names, extra barcode columns -- is derived from
# that single fixture in a temporary directory.

mex_dir <- function() {
  test_path("testdata", "10x_mex")
}

mex_ids <- function() {
  sprintf("ENSG%011d", seq_len(12L))
}

# the fixture symbols, duplicates included
mex_symbols <- function() {
  c(
    "GeneA", "GeneB", "GeneB", "GeneC", "GeneC", "GeneD",
    "GeneE", "GeneF", "GeneG", "GeneH", "GeneI", "GeneJ"
  )
}

# ... and the same names as `unique.features = TRUE` leaves them
mex_features <- function() {
  make.unique(mex_symbols())
}

mex_barcodes <- function() {
  c(
    "AAACCTGAGAAACCAT-1", "AAACCTGAGAAACCGC-1", "AAACCTGAGAAAGTGG-1",
    "AAACCTGAGAAATCCA-1", "AAACCTGAGAAATGCC-1", "AAACCTGAGAACTCGG-1",
    "AAACCTGAGAAGGCCT-1", "AAACCTGAGAAGTACC-1"
  )
}

# The value rule of the fixture matrix, as a dense (and unnamed) matrix
mex_values <- function(n.features = 12L, n.cells = 8L) {
  values <- matrix(0, nrow = n.features, ncol = n.cells)
  for (i in seq_len(n.features)) {
    for (j in seq_len(n.cells)) {
      if ((i + j) %% 3 == 0) {
        values[i, j] <- i + 10 * j
      }
    }
  }
  values
}

# Lines of a features file, as the three-column v3 table
mex_feature_lines <- function(
  symbols = mex_symbols(),
  types = "Gene Expression",
  ids = mex_ids()
) {
  paste(ids, symbols, types, sep = "\t")
}

mex_write_lines <- function(path, lines) {
  con <- gzfile(path, "w")
  on.exit(close(con))
  writeLines(lines, con)
}

mex_read_lines <- function(path) {
  con <- gzfile(path, "r")
  on.exit(close(con))
  readLines(con)
}

# Copy the fixture into a fresh temporary directory, replacing the tables
# passed in (given as the lines of the corresponding file)
mex_copy <- function(features = NULL, barcodes = NULL) {
  dir <- tempfile("mex-")
  dir.create(dir)
  files <- c("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")
  stopifnot(all(file.copy(file.path(mex_dir(), files), dir)))
  if (!is.null(features)) {
    mex_write_lines(file.path(dir, "features.tsv.gz"), features)
  }
  if (!is.null(barcodes)) {
    mex_write_lines(file.path(dir, "barcodes.tsv.gz"), barcodes)
  }
  dir
}

# A cache root that does not exist yet
mex_cache <- function() {
  tempfile("bpcells-")
}

# Materialise either backend, without BPCells' "this may use lots of memory"
# message/warning, which is pointless at fixture size
mex_dense <- function(x) {
  suppressMessages(suppressWarnings(as.matrix(x)))
}

test_that("read10xMtx loads a v3 MEX directory into memory", {
  counts <- read10xMtx(mex_dir(), bpcells.dir = FALSE)

  expect_s4_class(counts, "dgCMatrix")
  expect_identical(dim(counts), c(12L, 8L))
  expect_identical(rownames(counts), mex_features())
  expect_identical(colnames(counts), mex_barcodes())
  expect_equal(unname(mex_dense(counts)), mex_values())
})

test_that("read10xMtx matches Seurat::Read10X in memory", {
  expect_equal(read10xMtx(mex_dir()), Seurat::Read10X(mex_dir()))
  expect_equal(
    read10xMtx(mex_dir(), gene.column = 1),
    Seurat::Read10X(mex_dir(), gene.column = 1)
  )
})

test_that("read10xMtx takes the feature names from `gene.column`", {
  counts <- read10xMtx(mex_dir(), gene.column = 1)

  expect_identical(rownames(counts), mex_ids())
})

test_that("read10xMtx makes duplicated feature names unique", {
  counts <- read10xMtx(mex_dir())

  expect_equal(anyDuplicated(rownames(counts)), 0L)
  expect_identical(
    rownames(counts)[2:5],
    c("GeneB", "GeneB.1", "GeneC", "GeneC.1")
  )
})

test_that("read10xMtx replaces NA feature names with the feature IDs", {
  symbols <- mex_symbols()
  # a literal "NA" field, which the features reader turns into an NA name
  symbols[6] <- "NA"
  dir <- mex_copy(features = mex_feature_lines(symbols = symbols))

  expect_warning(counts <- read10xMtx(dir), "Some features names are NA")
  expect_identical(rownames(counts)[6], mex_ids()[6])

  skip_if_not_installed("BPCells")
  expect_warning(
    lazy <- suppressMessages(read10xMtx(dir, bpcells.dir = mex_cache())),
    "Some features names are NA"
  )
  expect_identical(rownames(lazy)[6], mex_ids()[6])
})

test_that("read10xMtx reads the cell names from `cell.column`", {
  barcodes <- paste(mex_barcodes(), sprintf("cell%d", seq_len(8L)), sep = "\t")
  dir <- mex_copy(barcodes = barcodes)

  expect_identical(colnames(read10xMtx(dir)), mex_barcodes())

  counts <- read10xMtx(dir, cell.column = 2)
  expect_identical(colnames(counts), sprintf("cell%d", seq_len(8L)))
})

test_that("read10xMtx returns one matrix per feature type", {
  types <- c(rep("Gene Expression", 10L), rep("Antibody Capture", 2L))
  dir <- mex_copy(features = mex_feature_lines(types = types))

  expect_message(counts <- read10xMtx(dir), "more than one type")
  expect_identical(names(counts), c("Gene Expression", "Antibody Capture"))
  expect_equal(dim(counts[["Gene Expression"]]), c(10L, 8L))
  expect_equal(dim(counts[["Antibody Capture"]]), c(2L, 8L))
  expect_identical(
    rownames(counts[["Antibody Capture"]]),
    mex_features()[11:12]
  )
  expect_equal(
    unname(mex_dense(counts[["Gene Expression"]])),
    mex_values()[1:10, ]
  )
  expect_equal(
    unname(mex_dense(counts[["Antibody Capture"]])),
    mex_values()[11:12, ]
  )

  skip_if_not_installed("BPCells")
  lazy <- suppressMessages(read10xMtx(dir, bpcells.dir = mex_cache()))
  expect_identical(names(lazy), names(counts))
  expect_equal(
    unname(mex_dense(lazy[["Antibody Capture"]])),
    mex_values()[11:12, ]
  )
})

test_that("read10xMtx reads pre-v3 MEX directories", {
  dir <- mex_copy()
  # pre-v3: uncompressed files plus a 2-column genes.tsv, no feature types
  genes <- sub(
    "\tGene Expression$",
    "",
    mex_read_lines(file.path(dir, "features.tsv.gz"))
  )
  writeLines(
    mex_read_lines(file.path(dir, "matrix.mtx.gz")),
    file.path(dir, "matrix.mtx")
  )
  writeLines(
    mex_read_lines(file.path(dir, "barcodes.tsv.gz")),
    file.path(dir, "barcodes.tsv")
  )
  writeLines(genes, file.path(dir, "genes.tsv"))
  unlink(
    file.path(
      dir,
      c("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")
    )
  )

  counts <- read10xMtx(dir)
  expect_identical(rownames(counts), mex_features())
  expect_identical(colnames(counts), mex_barcodes())
  expect_equal(unname(mex_dense(counts)), mex_values())

  skip_if_not_installed("BPCells")
  lazy <- suppressMessages(read10xMtx(dir, bpcells.dir = mex_cache()))
  expect_identical(rownames(lazy), mex_features())
  expect_equal(unname(mex_dense(lazy)), mex_values())
})

test_that("read10xMtx reports the missing MEX files in order", {
  dir <- tempfile("mex-")
  dir.create(dir)

  expect_error(
    .read10xMtxPaths(dir),
    "Barcode file missing. Expecting barcodes.tsv.gz",
    fixed = TRUE
  )
  file.create(file.path(dir, "barcodes.tsv.gz"))
  expect_error(
    .read10xMtxPaths(dir),
    "Gene name or features file missing. Expecting features.tsv.gz",
    fixed = TRUE
  )
  file.create(file.path(dir, "features.tsv.gz"))
  expect_error(
    .read10xMtxPaths(dir),
    "Expression matrix file missing. Expecting matrix.mtx.gz",
    fixed = TRUE
  )
})

test_that("read10xMtx reports a missing matrix in pre-v3 directories", {
  dir <- mex_copy()
  # only `genes.tsv` decides the pre-v3 layout, so its content is irrelevant
  # here: the check fails before anything is read
  file.copy(file.path(dir, "features.tsv.gz"), file.path(dir, "genes.tsv"))
  file.copy(file.path(dir, "barcodes.tsv.gz"), file.path(dir, "barcodes.tsv"))
  unlink(file.path(dir, "matrix.mtx.gz"))

  expect_error(
    .read10xMtxPaths(dir),
    "Expression matrix file missing. Expecting matrix.mtx",
    fixed = TRUE
  )
})

test_that("read10xMtx surfaces missing files through the on-disk backend", {
  skip_if_not_installed("BPCells")
  dir <- tempfile("mex-")
  dir.create(dir)

  expect_error(
    read10xMtx(dir, bpcells.dir = mex_cache()),
    "Barcode file missing. Expecting barcodes.tsv.gz",
    fixed = TRUE
  )
})

test_that("read10xMtx validates its arguments", {
  expect_error(
    read10xMtx(c(mex_dir(), mex_dir()), bpcells.dir = FALSE),
    "'data.dir' must be a single directory path",
    fixed = TRUE
  )
  expect_error(
    read10xMtx(mex_dir(), bpcells.dir = TRUE),
    "'bpcells.dir' must be FALSE, NULL, or a single directory path",
    fixed = TRUE
  )
  expect_error(
    read10xMtx(mex_dir(), bpcells.dir = c("a", "b")),
    "'bpcells.dir' must be FALSE, NULL, or a single directory path",
    fixed = TRUE
  )
})

test_that("read10xMtx rejects a `gene.column` past the last features column", {
  skip_if_not_installed("BPCells")

  expect_error(
    read10xMtx(mex_dir(), gene.column = 4, bpcells.dir = mex_cache()),
    "gene.column was set to 4",
    fixed = TRUE
  )
})

test_that("read10xMtx streams a MEX directory into a BPCells matrix", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()

  expect_message(
    lazy <- read10xMtx(mex_dir(), bpcells.dir = cache),
    "Writing BPCells matrix to"
  )
  expect_true(methods::is(lazy, "IterableMatrix"))
  expect_identical(dim(lazy), c(12L, 8L))
  expect_identical(rownames(lazy), mex_features())
  expect_identical(colnames(lazy), mex_barcodes())
  expect_equal(unname(mex_dense(lazy)), mex_values())
  expect_true(dir.exists(file.path(cache, "matrix_gene2_cell1_unique")))
})

test_that("read10xMtx reuses an existing BPCells matrix", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()
  first <- suppressMessages(read10xMtx(mex_dir(), bpcells.dir = cache))

  expect_message(
    second <- read10xMtx(mex_dir(), bpcells.dir = cache),
    "Reusing BPCells matrix at"
  )
  expect_equal(dim(second), dim(first))
  expect_equal(unname(mex_dense(second)), unname(mex_dense(first)))
})

test_that("read10xMtx keeps caches of different naming options apart", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()
  by.symbol <- suppressMessages(read10xMtx(mex_dir(), bpcells.dir = cache))
  by.id <- suppressMessages(
    read10xMtx(mex_dir(), gene.column = 1, bpcells.dir = cache)
  )

  # one cache each: otherwise the second read would silently reuse the row
  # names of the first one
  expect_true(dir.exists(file.path(cache, "matrix_gene2_cell1_unique")))
  expect_true(dir.exists(file.path(cache, "matrix_gene1_cell1_unique")))
  expect_identical(rownames(by.symbol), mex_features())
  expect_identical(rownames(by.id), mex_ids())
})

test_that("read10xMtx refuses an incomplete cache directory", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()
  dir.create(file.path(cache, "matrix_gene2_cell1_unique"), recursive = TRUE)

  expect_error(
    read10xMtx(mex_dir(), bpcells.dir = cache),
    "is not a complete BPCells matrix directory",
    fixed = TRUE
  )
})

test_that("read10xMtx refuses a cache built from another matrix", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()
  suppressMessages(read10xMtx(mex_dir(), bpcells.dir = cache))

  # one barcode less: the cached 12 x 8 no longer matches this directory
  dir <- mex_copy(barcodes = mex_barcodes()[1:7])
  error <- NULL
  expect_message(
    error <- tryCatch(
      read10xMtx(dir, bpcells.dir = cache),
      error = identity
    ),
    "Reusing BPCells matrix at"
  )
  expect_s3_class(error, "error")
  expect_match(conditionMessage(error), "does not match", fixed = TRUE)
})

test_that("read10xMtx defaults to a session cache under tempdir()", {
  skip_if_not_installed("BPCells")
  root <- file.path(tempdir(), "read10xMtx_bpcells")
  unlink(root, recursive = TRUE)

  lazy <- suppressMessages(read10xMtx(mex_dir(), bpcells.dir = NULL))
  expect_true(dir.exists(root))
  expect_length(list.files(root), 1L)
  expect_equal(unname(mex_dense(lazy)), mex_values())

  # a second read of the same directory hits that cache
  expect_message(
    read10xMtx(mex_dir(), bpcells.dir = NULL),
    "Reusing BPCells matrix at"
  )
  unlink(root, recursive = TRUE)
})

test_that("read10xMtx keeps duplicated names when unique.features is FALSE", {
  skip_if_not_installed("BPCells")
  cache <- mex_cache()
  # Seurat::Read10X() -- the in-memory backend -- drops the feature names
  # altogether in that case, so only the on-disk backend, which keeps them
  # duplicates and all, is asserted here
  lazy <- suppressMessages(
    read10xMtx(mex_dir(), unique.features = FALSE, bpcells.dir = cache)
  )

  expect_identical(rownames(lazy), mex_symbols())
  expect_equal(unname(mex_dense(lazy)), mex_values())
  expect_true(dir.exists(file.path(cache, "matrix_gene2_cell1_dup")))
})
