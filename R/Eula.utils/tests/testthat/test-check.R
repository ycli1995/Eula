
test_that("checkColumns: existing columns", {
  data("cars")

  expect_invisible(checkColumns(cars, c("dist")))
  expect_invisible(checkColumns(cars, c("speed", "dist")))
  expect_invisible(checkColumns(cars, c("dist", "dist")))
  expect_invisible(checkColumns(cars, factor("dist")))
  expect_invisible(checkColumns(cars[0, ], "dist"))
})

test_that("checkColumns: missing or empty selection", {
  data("cars")

  expect_error(checkColumns(cars, cols = NULL))
  expect_error(checkColumns(cars, character(0)))
  expect_error(checkColumns(cars, c("speed", "dist", "col1")))
  expect_error(checkColumns(cars, c("dist", "col1")))
  expect_error(checkColumns(cars, c("col1", "col2")))
})

test_that("checkColumns: unusable selectors and input", {
  data("cars")

  # selectors that can never match a column name
  for (cols in list(1, TRUE, NA_character_, " zzz", c("dist", NA))) {
    expect_error(checkColumns(cars, cols))
  }

  # input without any column names
  cases <- list(list(dist = 1:3), c(dist = 1:3), matrix(1:6, nrow = 3))
  for (x in cases) {
    expect_error(checkColumns(x, "dist"))
  }
})

test_that("checkKeys: input and key types", {
  # x must be a list
  for (x in list(character(), 1:10, NULL, factor("A"))) {
    expect_error(checkKeys(x, c("A", "BB", "c")))
  }

  # nothing selected means nothing to check
  ll <- list(A = 1, BB = 2, c = "")
  expect_invisible(checkKeys(ll, character(0)))
  expect_invisible(checkKeys(ll, NULL))

  # keys must be a character vector
  for (bad in list(1, TRUE, factor("A"))) {
    expect_error(checkKeys(ll, bad))
  }
})

test_that("checkKeys: missing and empty values", {
  keys <- c("A", "BB", "c")

  # a key is missing when absent or when its value has length zero
  ll <- list(A = NULL, BB = 1:2, c = character())
  expect_error(checkKeys(ll, keys))
  for (value in list(list(), data.frame(), integer(0))) {
    expect_error(checkKeys(list(A = value), "A"))
  }

  # NA and non-empty values are present, duplicated keys are harmless
  expect_invisible(checkKeys(list(A = NA), "A"))
  expect_invisible(checkKeys(list(A = ""), "A"))
  expect_invisible(checkKeys(list(A = 1, B = 2), c("A", "A")))

  ll$A <- c("A", "B")
  expect_error(checkKeys(ll, keys))

  ll$c <- NA
  expect_invisible(checkKeys(ll, keys))

  # names are matched exactly, no partial matching
  expect_error(checkKeys(list(AA = 1), "A"))
  expect_error(checkKeys(list(1, 2), "A"))
  expect_error(checkKeys(list(), "A"))

  # a data.frame is a list, so keys are checked by column length
  expect_invisible(checkKeys(data.frame(A = 1:3, B = 4:6), "A"))
  expect_error(checkKeys(data.frame(A = integer(0)), "A"))
})

test_that("checkKeys: allow.null", {
  keys <- c("A", "BB", "c")

  # allow.null = TRUE only checks that the key exists, not that it is non-empty
  empty.ll <- list(A = NULL, BB = integer(0), c = list())
  expect_error(checkKeys(empty.ll, keys))
  expect_invisible(checkKeys(empty.ll, keys, allow.null = TRUE))
  expect_invisible(
    checkKeys(data.frame(A = integer(0)), "A", allow.null = TRUE)
  )

  # names that do not exist still fail when allow.null = TRUE
  expect_error(checkKeys(list(AA = 1), "A", allow.null = TRUE))
  expect_error(checkKeys(list(1, 2), "A", allow.null = TRUE))
  expect_error(checkKeys(list(), "A", allow.null = TRUE))
})

test_that("validCharacters: NA and NaN", {
  # NA of every atomic type and NaN are invalid
  for (x in list(NA, NA_character_, NA_integer_, NA_real_, NA_complex_, NaN)) {
    expect_false(validCharacters(x))
  }
})

test_that("validCharacters: values", {
  # empty strings are invalid, other non-NA values are valid
  x <- c("", NA_character_, "A")
  y <- c(FALSE, FALSE, TRUE)
  expect_length(validCharacters(x), length(x))
  expect_equal(validCharacters(x), y)
  expect_true(validCharacters(" "))
  expect_equal(validCharacters(c(0, 1.5, -2, Inf, -Inf)), rep(TRUE, 5))
  expect_equal(validCharacters(c(TRUE, FALSE, NA)), c(TRUE, TRUE, FALSE))

  # output keeps the input length and names
  expect_identical(validCharacters(character(0)), logical(0))
  expect_equal(validCharacters(c(a = "x", b = "")), c(a = TRUE, b = FALSE))

  # factors are checked through their labels
  expect_equal(validCharacters(factor(c("a", "", NA))), c(TRUE, FALSE, FALSE))
})

test_that("validCharacters: input shape", {
  # only one-dimensional atomic vectors are accepted
  cases <- list(
    matrix("a"), 
    data.frame(a = "x"), 
    list("a"), 
    list("a", ""), 
    datasets::cars
  )
  for (x in cases) {
    expect_error(validCharacters(x))
  }
})

test_that("checkPackages: installed packages", {
  ok.pkgs <- c("base", "utils")

  expect_invisible(checkPackages(ok.pkgs))
  expect_null(checkPackages(ok.pkgs))

  # nothing requested means nothing to check
  expect_invisible(checkPackages())
  expect_invisible(checkPackages(NULL))
  expect_invisible(checkPackages(ok.pkgs, required = FALSE))
})

test_that("checkPackages: missing packages", {
  miss.pkgs <- c("not_found1", "not_found2")

  # missing packages raise an error or a warning
  expect_error(checkPackages(miss.pkgs))
  expect_error(checkPackages(c("base", "not_found1")))
  expect_warning(checkPackages(miss.pkgs, required = FALSE))
})

test_that("checkPackages: ... forwarding", {
  # `...` is forwarded to requireNamespace(): an installed but not yet loaded
  # package is not found when lib.loc points somewhere else
  candidates <- setdiff(
    rownames(utils::installed.packages()), 
    loadedNamespaces()
  )
  skip_if(
    length(candidates) == 0L, 
    "No installed but unloaded package available"
  )
  expect_error(checkPackages(candidates[1], lib.loc = tempdir()))
})
