test_that("normalizeFileName", {
  expect_equal(normalizeFileName("A/B"), "A_B")
  expect_equal(normalizeFileName("A B"), "A_B")
  expect_equal(normalizeFileName("A//B"), "A__B")
  expect_equal(normalizeFileName("A  B"), "A__B")
  expect_equal(normalizeFileName("A(B"), "A_B")
  expect_equal(normalizeFileName("A(B)"), "A_B_")
  expect_equal(normalizeFileName("A(B))"), "A_B__")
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

test_that("readTable", {
  df.file <- withr::local_tempfile(fileext = ".Rds")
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

  # Some logical value in `ans1` has been transform to numeric value,
  # so that `ans1` cannot be retrieved.
  # expect_equal(readYAML(out.file1, simplify = FALSE), ans2)
  expect_equal(readYAML(out.file2, simplify = FALSE), ans2)

  # Read empty yaml
  expect_equal(readYAML(NA), list())
  expect_equal(readYAML(character()), list())
})

test_that("mkdir", {
  dir <- file.path(withr::local_tempdir(), "testdir")
  mkdir(dir, chdir = TRUE)
  expect_equal(getwd(), dir)
})

test_that("readRDX", {
  obj <- list(A = 1, B = data.frame(1:3, letters[1:3]), C = matrix(1:10, 2, 5))

  file1 <- withr::local_tempfile(fileext = ".Rda")
  file2 <- withr::local_tempfile(fileext = ".RDS")
  save(obj, file = file1)
  saveRDS(obj, file = file2)

  expect_equal(readRDX(file1, verbose = FALSE), obj)
  expect_equal(readRDX(file2, verbose = FALSE), obj)
})
