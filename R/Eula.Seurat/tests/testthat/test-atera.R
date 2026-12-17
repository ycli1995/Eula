test_that(".AteraZipIndex works with real data", {
  skip_if(!is_large_test_enabled(), "Large tests are disabled.")
  skip_if(!requireNamespace("Seurat"), "Seurat is not installed.")

  data.dir <- get_test_data("Atera", "Atera_v1_WTA_S4C_Breast_Cancer_FF")
  zip.files <- list.files(data.dir, ".zip$", full.names = TRUE)
  for (file in zip.files) {
    expect_equal(.AteraZipIndex(file), Seurat:::.AteraZipIndex(file))
  }
})
