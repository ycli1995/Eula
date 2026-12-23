test_that("pasteFactors: default level order", {
  x <- factor(c("b", "a", "b", "a"), levels = c("b", "a"))
  y <- factor(c("2", "1", "1", "2"), levels = c("2", "1"))

  out <- pasteFactors(x, y)
  expect_s3_class(out, "factor")
  expect_length(out, length(x))
  # levels of x vary slowest and keep the order of the input levels
  expect_identical(levels(out), c("b_2", "b_1", "a_2", "a_1"))
  expect_identical(as.character(out), c("b_2", "a_1", "b_1", "a_2"))
})

test_that("pasteFactors: rev only reorders the levels", {
  x <- factor(c("b", "a", "b", "a"), levels = c("b", "a"))
  y <- factor(c("2", "1", "1", "2"), levels = c("2", "1"))

  out <- pasteFactors(x, y, rev = TRUE)
  # levels of y vary slowest now
  expect_identical(levels(out), c("b_2", "a_2", "b_1", "a_1"))
  # values stay "<x>_<y>", only their level positions change
  expect_identical(as.character(out), as.character(pasteFactors(x, y)))
  expect_identical(nlevels(out), nlevels(pasteFactors(x, y)))
})

test_that("pasteFactors: a single level on either side ignores rev", {
  x <- factor(c("b", "a", "b"), levels = c("b", "a"))
  one <- rep("only", length(x))

  expect_identical(pasteFactors(x, one), pasteFactors(x, one, rev = TRUE))
  expect_identical(pasteFactors(one, x), pasteFactors(one, x, rev = TRUE))
  expect_identical(
    as.character(pasteFactors(one, x)),
    c("only_b", "only_a", "only_b")
  )
})

test_that("pasteFactors: non-factor input is factorised", {
  # as.factor() sorts the levels, so the crossing follows that order
  out <- pasteFactors(c("b", "a"), c(2, 2))
  expect_identical(levels(out), c("a_2", "b_2"))
  expect_identical(as.character(out), c("b_2", "a_2"))

  expect_identical(levels(pasteFactors(1:2, c(1L, 1L))), c("1_1", "2_1"))

  # ordered input gives back a plain factor
  expect_s3_class(pasteFactors(ordered(c("a", "b")), c("1", "1")), "factor")
})

test_that("pasteFactors: missing values propagate", {
  x <- factor(c(NA, "a", NA), levels = c("a", "NA"))
  out <- pasteFactors(x, factor(rep("c", 3)))

  # a true NA stays NA, it is not pasted into the level "NA_c"
  expect_identical(is.na(out), c(TRUE, FALSE, TRUE))
  # and it does not add a level of its own
  expect_identical(levels(out), c("a_c", "NA_c"))
  expect_identical(nlevels(out), 2L)

  # same from the other side
  out <- pasteFactors(factor(c("a", "a")), factor(c(NA, "1")))
  expect_identical(is.na(out), c(TRUE, FALSE))
})

test_that("pasteFactors: unused levels are kept", {
  x <- factor(c("a", "a"), levels = c("a", "b", "c"))

  out <- pasteFactors(x, c("1", "1"))
  expect_identical(levels(out), c("a_1", "b_1", "c_1"))
  expect_identical(nlevels(out), nlevels(x))

  # the level space is the full product of both level sets
  x <- factor(c("a", "b", "c"))
  y <- factor(c("1", "2", "3"))
  expect_identical(nlevels(pasteFactors(x, y)), nlevels(x) * nlevels(y))
})

test_that("pasteFactors: custom separator", {
  expect_identical(levels(pasteFactors("a", "b", collapse = ":")), "a:b")
  expect_identical(levels(pasteFactors("a", "b", collapse = "")), "ab")
})

test_that("pasteFactors: duplicated combinations are merged", {
  # "a_b" + "c" and "a" + "b_c" both paste to "a_b_c"
  x <- factor(c("a_b", "a"), levels = c("a_b", "a"))
  y <- factor(c("c", "b_c"), levels = c("c", "b_c"))

  out <- pasteFactors(x, y)
  expect_s3_class(out, "factor")
  expect_identical(as.character(out), c("a_b_c", "a_b_c"))
  expect_true(out[1] == out[2])
  # both combinations share a single level, so one level is lost
  expect_identical(nlevels(out), nlevels(x) * nlevels(y) - 1L)
  expect_identical(levels(out), c("a_b_c", "a_b_b_c", "a_c"))

  # rev merges the same pairs and only reorders the levels
  rev.out <- pasteFactors(x, y, rev = TRUE)
  expect_identical(as.character(rev.out), as.character(out))
  expect_identical(levels(rev.out), c("a_b_c", "a_c", "a_b_b_c"))
})

test_that("pasteFactors: duplicated combinations with an empty separator", {
  # "Aa" + "b" and "A" + "ab" both paste to "Aab"
  x <- factor(c("Aa", "A"), levels = c("Aa", "A"))
  y <- factor(c("b", "ab"), levels = c("b", "ab"))

  out <- pasteFactors(x, y, collapse = "")
  expect_identical(as.character(out), c("Aab", "Aab"))
  expect_true(out[1] == out[2])
  expect_identical(levels(out), c("Aab", "Aaab", "Ab"))
  expect_identical(nlevels(out), 3L)
  expect_identical(
    levels(pasteFactors(x, y, collapse = "", rev = TRUE)),
    c("Aab", "Ab", "Aaab")
  )
})

test_that("pasteFactors: unusable arguments", {
  expect_error(pasteFactors(c("a", "a"), c("b", "b"), collapse = c("_", "-")))
  expect_error(pasteFactors(c("a", "b"), "c"))
})

test_that("pasteFactors: empty input", {
  out <- pasteFactors(factor(), factor())
  expect_s3_class(out, "factor")
  expect_length(out, 0L)
  expect_identical(nlevels(out), 0L)
})
