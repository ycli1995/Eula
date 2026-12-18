# Create a temporary text file holding `lines`. The file is removed when the
# calling test finishes.
local_text_file <- function(lines, fileext = ".txt") {
  path <- withr::local_tempfile(fileext = fileext, .local_envir = parent.frame())
  writeLines(lines, path)
  path
}

test_that("normalizeFileName", {
  expect_equal(normalizeFileName("A/B"), "A_B")
  expect_equal(normalizeFileName("A B"), "A_B")
  expect_equal(normalizeFileName("A//B"), "A__B")
  expect_equal(normalizeFileName("A  B"), "A__B")
  expect_equal(normalizeFileName("A(B"), "A_B")
  expect_equal(normalizeFileName("A(B)"), "A_B_")
  expect_equal(normalizeFileName("A(B))"), "A_B__")

  # Vectorised input is normalised element by element
  expect_equal(normalizeFileName(c("a/b", "c d")), c("a_b", "c_d"))

  # Empty strings, NA and factors are passed through by gsub()
  expect_equal(normalizeFileName(""), "")
  expect_equal(normalizeFileName(NA_character_), NA_character_)
  expect_equal(normalizeFileName(factor("a b")), "a_b")

  # Already normalised input stays unchanged
  expect_equal(normalizeFileName("a_b_c_"), "a_b_c_")

  # Control characters are not touched
  expect_equal(normalizeFileName("a\tb\nc"), "a\tb\nc")

  # TODO: Windows separators and characters that are illegal in Windows file
  # names (":", "*", "?", ...) are left as-is. Pin the current behaviour so
  # that a fix shows up here as a failure instead of passing silently.
  expect_equal(normalizeFileName("D:\\proj\\a b.txt"), "D:\\proj\\a_b.txt")
  expect_equal(normalizeFileName("a:b*c?.txt"), "a:b*c?.txt")
})

test_that("readRDX", {
  rds.file <- withr::local_tempfile(fileext = ".Rds")
  rda.file <- withr::local_tempfile(fileext = ".Rda")

  aa <- list(A = 1, B = 2, C = letters[1:3], D = logical())
  bb <- list(a = 3, b = 4, c = LETTERS[1:5], d = NULL)

  saveRDS(aa, rds.file)
  aa2 <- readRDX(rds.file, verbose = FALSE)
  expect_equal(aa2, aa)

  save(aa, file = rda.file)
  aa3 <- readRDX(rda.file, verbose = FALSE)
  expect_equal(aa3, aa)

  # Only fetch the first object in an .Rda file
  save(aa, bb, file = rda.file)
  aa3 <- readRDX(rda.file, verbose = FALSE)
  expect_equal(aa3, aa)
})

test_that("readRDX supports every compression and save version", {
  obj <- list(A = 1, B = data.frame(1:3, letters[1:3]))

  # The magic-number detection must not depend on the compression algorithm
  for (compress in c("xz", "bzip2")) {
    rda.file <- withr::local_tempfile(fileext = ".Rda")
    rds.file <- withr::local_tempfile(fileext = ".Rds")
    save(obj, file = rda.file, compress = compress)
    saveRDS(obj, rds.file, compress = compress)
    expect_equal(readRDX(rda.file, verbose = FALSE), obj)
    expect_equal(readRDX(rds.file, verbose = FALSE), obj)
  }

  raw.file <- withr::local_tempfile(fileext = ".Rda")
  save(obj, file = raw.file, compress = FALSE)
  expect_equal(readRDX(raw.file, verbose = FALSE), obj)

  # Version 2 writes "RDX2", version 3 writes "RDX3"
  for (version in c(2, 3)) {
    version.file <- withr::local_tempfile(fileext = ".Rda")
    save(obj, file = version.file, version = version)
    expect_equal(readRDX(version.file, verbose = FALSE), obj)
  }
})

test_that("readRDX returns the first object whatever its type", {
  fn <- function(x) x
  other <- 1

  rda.file <- withr::local_tempfile(fileext = ".Rda")
  save(fn, other, file = rda.file)
  expect_true(is.function(readRDX(rda.file, verbose = FALSE)))
})

test_that("readRDX verbose message and Load alias", {
  obj <- list(A = 1)
  rds.file <- withr::local_tempfile(fileext = ".Rds")
  saveRDS(obj, rds.file)

  expect_message(readRDX(rds.file), "Loading: ")
  expect_silent(readRDX(rds.file, verbose = FALSE))
  expect_equal(suppressMessages(Load(rds.file)), obj)
})

test_that("readRDX fails on unusable input", {
  missing.file <- file.path(withr::local_tempdir(), "missing.Rda")
  expect_error(readRDX(missing.file, verbose = FALSE), "does not exist")

  # TODO: both messages come from the fallback readRDS() and never mention
  # the offending file. Pin them so a clearer error is a visible change.
  empty.file <- local_text_file(character(), ".Rda")
  expect_error(readRDX(empty.file, verbose = FALSE), "argument is of length zero")

  text.file <- local_text_file("hello", ".Rda")
  expect_error(readRDX(text.file, verbose = FALSE), "unknown input format")
})

test_that("readTable", {
  df.file <- withr::local_tempfile(fileext = ".tsv")
  csv.file <- withr::local_tempfile(fileext = ".csv")

  df <- data.frame(
    Cells = letters[1:10],
    n1 = runif(10) * 100,
    n2 = 1:10,
    "logi var" = sample(c(TRUE, FALSE), 10, replace = TRUE),
    char = sample(letters, 10),
    check.names = FALSE
  )

  writeTable(df, df.file)
  expect_equal(readTable(df.file), df)

  # sep = ","
  writeTable(df, csv.file, sep = ",")
  expect_equal(readTable(csv.file, sep = ","), df)

  # Set row.names
  rownames(df) <- df[["Cells"]]
  expect_equal(readTable(df.file, row.names = "Cells"), df)

  # keep.row.names = FALSE
  expect_equal(
    readTable(df.file, row.names = "Cells", keep.row.names = FALSE),
    df[, -1]
  )
})

test_that("readTable passes parsing options through to fread", {
  df <- data.frame(Cells = letters[1:4], v = 1:4, check.names = FALSE)
  tsv.file <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df, tsv.file)

  # header = FALSE turns the header line into a regular data row
  out <- readTable(tsv.file, header = FALSE)
  expect_equal(dim(out), c(5L, 2L))
  expect_equal(names(out), c("V1", "V2"))

  expect_s3_class(readTable(tsv.file, data.table = TRUE), "data.table")
  expect_equal(nrow(readTable(tsv.file, nrows = 2)), 2L)
  expect_equal(names(readTable(tsv.file, select = "v")), "v")
})

test_that("readTable row.names edge cases", {
  df <- data.frame(Cells = letters[1:4], v = 1:4, check.names = FALSE)
  tsv.file <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df, tsv.file)

  # Numeric keys are coerced to character row names
  num.file <- local_text_file(c("id\tv", "10\t1", "20\t2"), ".tsv")
  expect_equal(rownames(readTable(num.file, row.names = "id")), c("10", "20"))

  # Unknown column: a base R message that never mentions `row.names`
  expect_error(readTable(tsv.file, row.names = "nope"), "undefined columns selected")

  # Duplicated keys warn first, then fail
  dup.file <- local_text_file(c("Cells\tv", "a\t1", "a\t2"), ".tsv")
  expect_warning(try(readTable(dup.file, row.names = "Cells"), silent = TRUE), "non-unique")

  # TODO: `data.table = TRUE` is incompatible with `row.names` because
  # data.tables have no row names. Pin the failure until the API decides
  # whether to reject or ignore the combination.
  expect_error(
    readTable(tsv.file, row.names = "Cells", data.table = TRUE),
    "row\\.names"
  )
})

test_that("readTable on degenerate tables", {
  # Header line only
  header.only <- local_text_file("a\tb", ".tsv")
  expect_equal(dim(readTable(header.only)), c(0L, 2L))

  # Zero-row data frame
  empty.file <- withr::local_tempfile(fileext = ".tsv")
  writeTable(data.frame(a = numeric(), b = character()), empty.file)
  expect_equal(dim(readTable(empty.file)), c(0L, 2L))

  # Duplicated column names survive untouched
  dup.col <- local_text_file(c("a\ta", "1\t2"), ".tsv")
  expect_equal(names(readTable(dup.col)), c("a", "a"))

  # TODO: a separator mismatch silently yields a single column instead of
  # reporting a parse failure.
  csv.file <- withr::local_tempfile(fileext = ".csv")
  writeTable(data.frame(Cells = letters[1:4], v = 1:4), csv.file, sep = ",")
  out <- readTable(csv.file)
  expect_equal(dim(out), c(4L, 1L))
  expect_equal(names(out), "Cells,v")
})

test_that("readTable round-trips NA, Inf and non-ASCII values", {
  df <- data.frame(
    x = c("中文", NA, "a b"),
    y = c(1.5, NA, Inf),
    check.names = FALSE
  )

  tsv.file <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df, tsv.file, fileEncoding = "UTF-8")
  expect_equal(readTable(tsv.file, encoding = "UTF-8"), df)
})

test_that("writeTable options", {
  df <- data.frame(a = c("x y", "z"), b = 1:2)

  quoted <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df, quoted, quote = TRUE)
  expect_equal(readTable(quoted), df)

  no.header <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df, no.header, col.names = FALSE)
  expect_equal(dim(readTable(no.header, header = FALSE)), c(2L, 2L))

  appended <- withr::local_tempfile(fileext = ".tsv")
  writeTable(df[1, ], appended)
  writeTable(df[2, ], appended, append = TRUE, col.names = FALSE)
  expect_equal(readTable(appended), df)
})

test_that("writeYAML and writeTable create missing parent directories", {
  root <- withr::local_tempdir()

  yaml.file <- file.path(root, "a", "b", "c", "test.yaml")
  writeYAML(list(a = 1), yaml.file)
  expect_true(file.exists(yaml.file))
  expect_equal(readYAML(yaml.file), list(a = 1))

  table.file <- file.path(root, "d", "e", "test.tsv")
  writeTable(data.frame(a = 1:2), table.file)
  expect_true(file.exists(table.file))
})

test_that("readYAML", {
  yaml.file <- test_path("testdata", "test.yaml")

  # `simplify = TRUE`
  ans1 <- list(
    int1 = c(1, 2, 30),
    int2 = c(10, 20, 30),
    int3 = c(2, TRUE, 3, FALSE),
    int4 = c(2, "A", 3),
    num1 = c(0, 1, 2),
    num2 = c(10, Inf, 20),
    num3 = c(1, "A", 2.5, Inf),
    num4 = c(10, TRUE, 20),
    char1 = c("A", 1),
    char2 = c("B", 3, FALSE),
    char3 = c("A", "BB", "C"),
    logi1 = FALSE,
    logi2 = c(TRUE, FALSE, TRUE),
    logi3 = c("yes", "no", TRUE),
    list1 = list(
      c(100, Inf),
      c(-Inf, 10)
    ),
    list2 = list(
      a1 = TRUE,
      a2 = c(10, "B")
    ),
    list3 = list(
      sub1 = list(c(200, Inf, 300)),
      sub2 = list(a = "A", b = TRUE, c = 3),
      sub3 = c("B", FALSE, 4)
    )
  )

  # `simplify = FALSE`. Don't unlist
  ans2 <- list(
    int1 = c(1, 2, 30),
    int2 = c(10, 20, 30),
    int3 = list(2, TRUE, 3, FALSE),
    int4 = list(2, "A", 3),
    num1 = c(0, 1, 2),
    num2 = c(10, Inf, 20),
    num3 = list(1, "A", 2.5, Inf),
    num4 = list(10, TRUE, 20),
    char1 = list("A", 1),
    char2 = list("B", 3, FALSE),
    char3 = c("A", "BB", "C"),
    logi1 = FALSE,
    logi2 = c(TRUE, FALSE, TRUE),
    logi3 = list("yes", "no", TRUE),
    list1 = list(
      c(100, Inf),
      c(-Inf, 10)
    ),
    list2 = list(
      a1 = TRUE,
      a2 = list(10, "B")
    ),
    list3 = list(
      sub1 = list(c(200, Inf, 300)),
      sub2 = list(a = "A", b = TRUE, c = 3),
      sub3 = list("B", FALSE, 4)
    )
  )

  expect_equal(readYAML(yaml.file, simplify = TRUE), ans1)
  expect_equal(readYAML(yaml.file, simplify = FALSE), ans2)

  out.file1 <- withr::local_tempfile(fileext = ".yaml")
  out.file2 <- withr::local_tempfile(fileext = ".yaml")

  writeYAML(ans1, out.file1)
  writeYAML(ans2, out.file2)
  expect_equal(readYAML(out.file1, simplify = TRUE), ans1)
  expect_equal(readYAML(out.file2, simplify = TRUE), ans1)

  # Writing `ans1` is lossy: `int3` and `num4` are numeric vectors, so their
  # logical values are stored as 2, 1, 3, 0 and come back as doubles. `ans1`
  # therefore cannot be retrieved with `simplify = FALSE`.
  lossy <- readYAML(out.file1, simplify = FALSE)
  expect_equal(lossy$int3, c(2, 1, 3, 0))
  expect_type(lossy$int3, "double")
  expect_equal(lossy$num4, c(10, 1, 20))

  expect_equal(readYAML(out.file2, simplify = FALSE), ans2)

  # Read empty yaml
  expect_equal(readYAML(NA), list())
  expect_equal(readYAML(character()), list())
})

test_that("readYAML on non-mapping documents", {
  # TODO: an empty file returns NULL while NA/character() return list();
  # unify the two so callers can always treat the result as a list.
  empty.file <- local_text_file(character(), ".yaml")
  expect_null(readYAML(empty.file))
  expect_null(readYAML(empty.file, simplify = FALSE))

  comment.file <- local_text_file("# only a comment", ".yaml")
  expect_null(readYAML(comment.file))

  # A scalar document is returned as is
  scalar.file <- local_text_file("just-a-string", ".yaml")
  expect_equal(readYAML(scalar.file), "just-a-string")

  # A top-level sequence is never a list, so `simplify` has no effect
  seq.file <- local_text_file(c("- 1", "- 2", "- 3"), ".yaml")
  expect_equal(readYAML(seq.file), c(1, 2, 3))
  expect_equal(readYAML(seq.file, simplify = FALSE), c(1, 2, 3))
})

test_that("readYAML input validation and handlers", {
  scalar.file <- local_text_file("just-a-string", ".yaml")

  expect_equal(readYAML(NULL), list())
  expect_equal(readYAML(NA_character_), list())

  # TODO: a file vector is not supported; the error comes from `if (is.na(file))`
  # and mentions no argument name.
  expect_error(readYAML(c(scalar.file, scalar.file)), "length > 1")

  missing.file <- file.path(withr::local_tempdir(), "missing.yaml")
  expect_error(readYAML(missing.file), "does not exist")

  # Custom handlers replace the defaults instead of extending them
  int.file <- local_text_file(c("- 1", "- 2", "- 3"), ".yaml")
  expect_type(readYAML(int.file, handlers = list(int = as.integer)), "integer")
})

test_that("readYAML resolves anchors and rejects duplicate keys", {
  anchor.file <- local_text_file(
    c("base: &base", "  x: 1", "copy:", "  <<: *base"),
    ".yaml"
  )
  expect_equal(
    readYAML(anchor.file),
    list(base = list(x = 1), copy = list(x = 1))
  )

  dup.file <- local_text_file(c("a: 1", "a: 2"), ".yaml")
  expect_error(readYAML(dup.file), "Duplicate map key")
})

test_that("readYAML keeps empty and NaN values", {
  null.file <- local_text_file(c("a: .nan", "b:", "c: ~"), ".yaml")
  out <- readYAML(null.file, simplify = FALSE)
  expect_true(is.nan(out$a))
  expect_null(out$b)
  expect_null(out$c)
})

test_that("writeYAML type handling", {
  # TODO: only `logical` and `character` have handlers, so other classes are
  # silently degraded. Dates become their numeric representation and factors
  # their labels.
  date.file <- withr::local_tempfile(fileext = ".yaml")
  writeYAML(data.frame(d = as.Date("2020-01-02"), f = factor("x")), date.file)
  out <- readYAML(date.file, simplify = FALSE)
  expect_equal(out$d, as.numeric(as.Date("2020-01-02")))
  expect_equal(out$f, "x")

  # A NULL element becomes the YAML null literal
  null.file <- withr::local_tempfile(fileext = ".yaml")
  writeYAML(list(a = 1, b = NULL), null.file)
  expect_equal(trimws(readLines(null.file)), c("a: 1.0", "b: ~"))
  expect_null(readYAML(null.file, simplify = FALSE)$b)

  # A scalar document round-trips
  scalar.file <- withr::local_tempfile(fileext = ".yaml")
  writeYAML(42, scalar.file)
  expect_equal(readYAML(scalar.file), 42)

  # Custom handlers replace the defaults instead of extending them
  custom.file <- withr::local_tempfile(fileext = ".yaml")
  writeYAML(
    list(a = TRUE),
    custom.file,
    handlers = list(logical = function(x) ifelse(x, "yes", "no"))
  )
  expect_equal(trimws(readLines(custom.file)), "a: 'yes'")
})

test_that("mkdir", {
  # Keep the working directory change inside this test
  withr::local_dir(withr::local_tempdir())

  dir <- file.path(getwd(), "testdir")
  wd <- getwd()

  # chdir = FALSE is the default: the directory is created, the working
  # directory stays put, and the result is returned invisibly
  expect_false(withVisible(mkdir(dir))$visible)
  expect_true(dir.exists(dir))
  expect_equal(getwd(), wd)

  # An existing directory reports failure instead of warning
  expect_false(mkdir(dir))

  # Missing intermediate levels are created as well
  nested <- file.path(getwd(), "a", "b", "c")
  expect_true(mkdir(nested))
  expect_true(dir.exists(nested))

  # TODO: only the first element of `path` is used; the rest is dropped
  # without a warning.
  extra <- c(file.path(getwd(), "one"), file.path(getwd(), "two"))
  mkdir(extra)
  expect_true(dir.exists(extra[1]))
  expect_false(dir.exists(extra[2]))

  # An unusable path reports failure instead of erroring
  expect_false(mkdir(NA_character_))

  # chdir = TRUE moves into the new directory
  target <- file.path(getwd(), "workdir")
  mkdir(target, chdir = TRUE)
  expect_equal(normalizePath(getwd()), normalizePath(target))
})
