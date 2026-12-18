test_that(".AteraZipIndex works with real data", {
  data.dir <- get_test_data("Atera", "Atera_outs")
  skip_if(length(data.dir) == 0,  "Large tests are disabled.")

  
  zip.files <- list.files(data.dir, ".zip$", full.names = TRUE)
  for (file in zip.files) {
    expect_equal(.AteraZipIndex(file), Seurat:::.AteraZipIndex(file))
  }
})
