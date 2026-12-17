# Check whether large tests are enabled
is_large_test_enabled <- function() {
  test <- tolower(Sys.getenv("EULA_SEURAT_LARGE_TEST", "false"))
  test == "true"
}

# Get the root directory of test data
get_test_data_root <- function() {
  root <- Sys.getenv("EULA_SEURAT_LARGE_TEST_DATA")
  root <- normalizePath(root)
  if (!nzchar(root)) {
    stop("`EULA_SEURAT_LARGE_TEST_DATA` is not configured.", call. = FALSE)
  }
  if (!dir.exists(root)) {
    stop("`EULA_SEURAT_LARGE_TEST_DATA` does not exist: ", root, call. = FALSE)
  }
  root
}

# Get a specific test data path
get_test_data <- function(...) {
  path <- file.path(get_test_data_root(), ...)
  if (!file.exists(path)) {
    stop("Test data does not exist: ", path, call. = FALSE)
  }
  normalizePath(path)
}
