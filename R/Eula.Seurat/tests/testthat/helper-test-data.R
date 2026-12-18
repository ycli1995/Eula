# Check whether large tests are enabled
is_large_test_enabled <- function(...) {
  test <- tolower(Sys.getenv("EULA_SEURAT_LARGE_TEST", "true"))
  test == "true"
}

# Get the root directory of test data
get_test_data_root <- function() {
  old.wd <- getwd()
  pkg.wd <- pkgload::pkg_path()
  setwd(pkg.wd)
  on.exit(setwd(old.wd))
  root <- normalizePath("large_test_data")
  if (dir.exists(root)) {
    return(root)
  }
  invisible()
}

# Get a specific test data path
get_test_data <- function(...) {
  if (!is_large_test_enabled()) {
    return(invisible())
  }
  root <- get_test_data_root()
  if (length(root) == 0) {
    return(invisible())
  }
  path <- file.path(root, ...)
  if (file.exists(path)) {
    return(normalizePath(path))
  }
  invisible()
}
