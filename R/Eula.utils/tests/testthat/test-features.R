# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Ground truth taken from a GRCh38 reference gene list
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# `testdata/name_list_subset.xls` holds 18 rows copied verbatim from the
# `genes/name_list.xls` of the 10x Genomics GRCh38-2024-A reference. As in the
# original, the file has no header and every line holds four tab-separated
# columns: Gene ID, Gene ID + symbol, symbol, type. A symbol shared by several
# genes is disambiguated in column 2 as SYMBOL_GENEID.
#
# The selection covers the first data line, a symbol that is a prefix of another
# one (A1BG / A1BG-AS1), symbols holding a hyphen and a dot, a triplicated
# symbol (MKKS), a duplicated symbol whose copies are of different types
# (SPATA13), and a near miss pair (TNFRSF10A / TNFRSF10A-DT).
#
# The annotation table is built the way `Eula.Seurat::readFData()` builds it:
# `id` is the Gene ID, `merge_name` and `unique_name` the disambiguated alias of
# column 2, `name` the symbol and `type` the feature type. Row names are either
# the Gene IDs (matrix rows indexed by ID) or `make.unique()` symbols (the
# layout readFData() returns).
reference_table <- function(index.by = c("id", "name")) {
  rows <- readTable(
    test_path("testdata", "name_list_subset.xls"),
    header = FALSE
  )
  out <- data.frame(
    id = rows[[1L]],
    merge_name = rows[[2L]],
    name = rows[[3L]],
    unique_name = rows[[2L]],
    type = rows[[4L]],
    stringsAsFactors = FALSE
  )
  rownames(out) <- switch(match.arg(index.by),
    id = out$id,
    name = make.unique(out$name)
  )
  out
}

test_that("getFeaturesID: reference subset fixture", {
  file <- test_path("testdata", "name_list_subset.xls")
  expect_true(file.exists(file))

  # the fixture keeps the layout of the source file: no header, four columns,
  # and Gene IDs in the first one
  rows <- readTable(file, header = FALSE)
  expect_identical(dim(rows), c(18L, 4L))
  expect_true(all(grepl("^ENSG[0-9]+$", rows[[1L]])))

  # column 2 disambiguates a symbol shared by several genes and repeats the
  # symbol when it is unique
  shared <- rows[[3L]] %in% rows[[3L]][duplicated(rows[[3L]])]
  expect_true(any(shared))
  expect_true(all(rows[[2L]][shared] != rows[[3L]][shared]))
  expect_true(all(rows[[2L]][!shared] == rows[[3L]][!shared]))
})

test_that("getFeaturesID: gene ID and symbol lookup", {
  object <- reference_table("id")

  # ground truth: the Gene ID of every key, in the case used as input
  cases <- c(
    ENSG00000141510 = "ENSG00000141510", # `id`
    ensg00000285508 = "ENSG00000285508", # `id`, lower case
    TP53 = "ENSG00000141510", # symbol
    cd3e = "ENSG00000198851", # symbol, lower case
    A1BG = "ENSG00000121410" # first data line of the file
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))
})

test_that("getFeaturesID: duplicated symbols", {
  object <- reference_table("id")

  # ground truth: symbols carried by more than one gene in the selection, with
  # the matches in file order
  cases <- list(
    MKKS = c("ENSG00000125863", "ENSG00000285508", "ENSG00000285723"),
    DDX11L16 = c("ENSG00000290355", "ENSG00000290824"),
    SPATA13 = c("ENSG00000182957", "ENSG00000228741"),
    `TNFRSF10A-DT` = c("ENSG00000246582", "ENSG00000250714"),

    # uniq drops extra matches only, it never drops a matched feature
    "TP53" = "ENSG00000141510"
  )
  out <- unname(getFeaturesID(object, names(cases)))
  ans <- unname(unlist(cases))
  expect_identical(out, ans)

  # uniq keeps the first gene in file order
  out <- unname(getFeaturesID(object, names(cases), uniq = TRUE))
  ans <- unname(unlist(lapply(cases, `[[`, 1)))
  expect_identical(out, ans)
})

test_that("getFeaturesID: disambiguated alias", {
  object <- reference_table("id")

  # ground truth: column 2 names one gene only, even when the symbol does not
  cases <- c(
    MKKS_ENSG00000285508 = "ENSG00000285508",
    mkks_ensg00000285723 = "ENSG00000285723", # lower case
    `TNFRSF10A-DT_ENSG00000246582` = "ENSG00000246582",
    DDX11L16_ENSG00000290824 = "ENSG00000290824"
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))
})

test_that("getFeaturesID: exact matching only", {
  object <- reference_table("id")

  # ground truth: names that share a prefix or a suffix are separate genes
  cases <- c(
    A1BG = "ENSG00000121410",
    `A1BG-AS1` = "ENSG00000268895",
    TNFRSF10A = "ENSG00000104689",
    `HLA-A` = "ENSG00000206503",
    `HLA-B` = "ENSG00000234745"
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))

  # near misses, untrimmed input and the empty string are not found
  misses <- c("A1BG-AS2", "TNFRSF10A-D", " TP53", "TP53 ", "")
  expect_warning(res <- getFeaturesID(object, misses))
  expect_length(res, 0L)

  expect_warning(keep <- getFeaturesID(object, misses, keep.not.found = TRUE))
  expect_identical(unname(keep), misses)
})

test_that("getFeaturesID: symbols with punctuation", {
  object <- reference_table("id")

  # ground truth: a symbol holding a hyphen and a dot, and a mitochondrial gene
  cases <- c(
    `CTC-338M12.4` = "ENSG00000233937",
    `ctc-338m12.4` = "ENSG00000233937", # lower case
    `MT-ND1` = "ENSG00000198888"
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))
})

test_that("getFeaturesID: row names built with make.unique()", {
  # This is the layout Seurat::Read10X returns, 
  # where a symbol ranks as a row name
  object <- reference_table("name")
  expect_identical(
    rownames(object)[object$name == "MKKS"],
    c("MKKS", "MKKS.1", "MKKS.2")
  )

  # a row name beats the `name` level of the same table: "MKKS" returns the one
  # gene whose row name is literally MKKS, not the three genes named MKKS
  cases <- c(MKKS = "MKKS", mkks.2 = "MKKS.2")
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))

  # the returned names index the table, whatever make.unique() numbered them
  cases <- c(
    mkks.1 = "ENSG00000285508",
    MKKS_ENSG00000285723 = "ENSG00000285723",
    spata13.1 = "ENSG00000228741"
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(names(out), names(cases))
  expect_identical(unname(object[out, "id"]), unname(cases))
})

test_that("getFeaturesID: lower case row names", {
  # the case of a row name must not matter either: the same table with its row
  # names lower cased still answers from the row names
  object <- reference_table("name")
  rownames(object) <- tolower(rownames(object))

  # one upper case query must return the single gene named `mkks`; falling
  # through to the `name` level would return the three genes named MKKS
  expect_identical(unname(getFeaturesID(object, "MKKS")), "mkks")

  # ground truth: the row name of every key, whatever case it is queried with
  cases <- c(
    MKKS = "mkks", # upper case query
    `Mkks.1` = "mkks.1", # mixed case query
    `mkks.2` = "mkks.2" # lower case query
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(cases))
  expect_identical(names(out), names(cases))

  # the other levels stay reachable when a row name does not carry the key
  expect_identical(
    unname(getFeaturesID(object, "ENSG00000125863")),
    "mkks"
  )
})

test_that("getFeaturesID: order and names preserved", {
  object <- reference_table("id")

  # ground truth: one ID for TP53, three for MKKS in file order, one for the
  # dotted symbol, all in input order
  cases <- list(
    ENSG00000141510 = "ENSG00000141510",
    mkks = c("ENSG00000125863", "ENSG00000285508", "ENSG00000285723"),
    `CTC-338M12.4` = "ENSG00000233937"
  )
  out <- getFeaturesID(object, names(cases))
  expect_identical(unname(out), unname(unlist(cases)))
  expect_identical(names(out), rep(names(cases), lengths(cases)))

  # a feature repeated in the input is looked up once per occurrence
  expect_identical(
    unname(getFeaturesID(object, rep("TP53", 2))),
    rep("ENSG00000141510", 2)
  )

  # non-character input is coerced through `as.character()`
  expect_identical(
    unname(getFeaturesID(object, factor("TP53"))), 
    "ENSG00000141510"
  )

  # empty input gives an empty character vector
  expect_identical(getFeaturesID(object, character(0)), character(0))
  expect_identical(getFeaturesID(object, NULL), character(0))
})

test_that("getFeaturesID: unmatched features", {
  object <- reference_table("id")

  # ground truth: the missing key is dropped by default and kept in place on
  # request, so that the output lines up with the input
  cases <- c(
    TP53 = "ENSG00000141510",
    `NO-SUCH-GENE` = "NO-SUCH-GENE",
    CD3E = "ENSG00000198851"
  )
  found <- c(1L, 3L)
  expect_warning(out <- getFeaturesID(object, names(cases)))
  expect_identical(unname(out), unname(cases[found]))
  expect_identical(names(out), names(cases)[found])

  # the warning is raised even when the missing feature is kept in place
  expect_warning(
    out <- getFeaturesID(object, names(cases), keep.not.found = TRUE)
  )
  expect_identical(unname(out), unname(cases))
  expect_identical(names(out), names(cases))

  # `NA` stays `NA` instead of turning into a fake ID
  expect_warning(
    res <- getFeaturesID(object, c("TP53", NA), keep.not.found = TRUE)
  )
  expect_identical(unname(res)[1L], "ENSG00000141510")
  expect_true(is.na(res[2L]))

  # several missing features are dropped the same way
  expect_warning(res <- getFeaturesID(object, c("X1", "X2", "X1")))
  expect_length(res, 0L)

  # nothing found at all still returns a character vector
  features <- c("X1", "X2")
  expect_warning(
    res <- getFeaturesID(object, features, keep.not.found = TRUE)
  )
  expect_identical(unname(res), features)
})

test_that("getFeaturesID: input validation", {
  object <- reference_table("id")

  # all four key columns are required
  for (col in c("id", "name", "unique_name", "merge_name")) {
    expect_error(
      getFeaturesID(object[, setdiff(names(object), col)], "TP53"),
      label = col
    )
  }

  # row names must be the canonical IDs, not the default row numbers
  no.row.names <- reference_table("id")
  rownames(no.row.names) <- NULL
  expect_error(getFeaturesID(no.row.names, "TP53"))

  # a data.table has no row names either, so it is rejected as well
  expect_error(getFeaturesID(data.table::as.data.table(object), "TP53"))

  # only the data.frame method exists
  expect_error(getFeaturesID("TP53", "TP53"))
  expect_error(getFeaturesID(as.matrix(object), "TP53"))
})
