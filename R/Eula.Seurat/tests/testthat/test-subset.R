# `pbmc_small` still ships a v3 `Assay`; coerce it so `subsetObj()` dispatches
# on `StdAssay` and the per-layer handling can be exercised
pbmc_assay5 <- function() {
  assay <- suppressWarnings(
    as(SeuratObject::pbmc_small[["RNA"]], Class = "Assay5")
  )
  expect_s4_class(assay, "StdAssay")
  assay
}

# `subset.StdAssay()` writes every layer back with `LayerData<-()`, which warns
# while the assay still carries the pre-subset cell and feature maps; silence
# those so that only unexpected warnings surface
subset_quietly <- function(object, ...) {
  suppressWarnings(subsetObj(object, ...))
}

test_that("subsetObj subsets the cells of a `StdAssay`", {
  assay <- pbmc_assay5()

  cells <- colnames(assay)
  features <- rownames(assay)
  layers <- SeuratObject::Layers(assay)
  expect_setequal(layers, c("counts", "data", "scale.data"))

  use.cells <- cells[1:10]
  out <- subset_quietly(assay, cells = use.cells)

  expect_s4_class(out, "StdAssay")
  expect_identical(colnames(out), use.cells)
  expect_identical(rownames(out), features)
  expect_equal(dim(out), c(length(features), length(use.cells)))
  for (layer in SeuratObject::Layers(out)) {
    expect_equal(
      SeuratObject::LayerData(out, layer = layer),
      SeuratObject::LayerData(assay, layer = layer)[, use.cells, drop = FALSE]
    )
  }
})

test_that("subsetObj subsets the features of a `StdAssay`", {
  assay <- pbmc_assay5()
  cells <- colnames(assay)
  features <- rownames(assay)

  use.features <- features[1:5]
  out <- subset_quietly(assay, features = use.features)

  expect_identical(rownames(out), use.features)
  expect_identical(colnames(out), cells)
  expect_equal(dim(out), c(length(use.features), length(cells)))
  for (layer in SeuratObject::Layers(out)) {
    layer.data <- SeuratObject::LayerData(out, layer = layer)
    old.layer.data <- SeuratObject::LayerData(assay, layer = layer)
    expect_identical(rownames(layer.data), use.features)
    expect_equal(layer.data, old.layer.data[use.features, , drop = FALSE])
  }
})

test_that(
  "subsetObj accepts positions of the cells and features of a `StdAssay`",
  {
    assay <- pbmc_assay5()

    use.cells <- 1:3
    use.features <- 2:4
    out <- subset_quietly(assay, cells = use.cells, features = use.features)

    expect_identical(colnames(out), colnames(assay)[use.cells])
    expect_identical(rownames(out), rownames(assay)[use.features])
  }
)

test_that("subsetObj subsets the layers of a `StdAssay`", {
  assay <- pbmc_assay5()
  cells <- colnames(assay)
  features <- rownames(assay)

  use.layers <- "counts"
  out <- subset_quietly(assay, layers = use.layers)

  expect_identical(SeuratObject::Layers(out), use.layers)
  expect_identical(SeuratObject::DefaultLayer(out), use.layers)
  expect_identical(colnames(out), cells)
  expect_identical(rownames(out), features)
  expect_equal(
    SeuratObject::LayerData(out, layer = use.layers),
    SeuratObject::LayerData(assay, layer = use.layers)
  )
})

test_that(
  "subsetObj keeps the `StdAssay` order of the surviving cells and features",
  {
    assay <- pbmc_assay5()

    use.cells <- rev(colnames(assay)[1:5])
    use.features <- rev(rownames(assay)[1:4])
    out <- subset_quietly(assay, cells = use.cells, features = use.features)

    # the surviving cells and features keep the order they have in `object`
    expect_identical(colnames(out), rev(use.cells))
    expect_identical(rownames(out), rev(use.features))
  }
)

test_that("subsetObj drops `StdAssay` layers that share no features", {
  assay <- pbmc_assay5()
  layers <- SeuratObject::Layers(assay)

  use.features <- rownames(assay)[1:5]
  # `scale.data` only carries the variable features, so it loses every feature
  # of the request and cannot be represented any more
  kept <- vapply(
    layers,
    function(layer) {
      layer.data <- SeuratObject::LayerData(assay, layer = layer)
      any(use.features %in% rownames(layer.data))
    },
    logical(1)
  )
  expect_identical(layers[kept], c("data", "counts"))

  out <- subset_quietly(assay, features = use.features)
  expect_identical(SeuratObject::Layers(out), layers[kept])
})

test_that("subsetObj drops `StdAssay` layers that share no cells", {
  assay <- pbmc_assay5()
  counts <- SeuratObject::LayerData(assay, layer = "counts")
  cells <- colnames(assay)
  features <- rownames(assay)

  # two layers covering different, overlapping sets of cells
  few.cells <- cells[1:5]
  all.cells <- cells[1:20]
  two.layers <- suppressWarnings(SeuratObject::CreateAssay5Object(list(
    few = counts[, few.cells],
    all = counts[, all.cells]
  )))
  layers <- SeuratObject::Layers(two.layers)
  expect_length(layers, 2L)

  # both layers keep at least one cell: neither is dropped
  use.cells <- cells[1:3]
  out <- subset_quietly(two.layers, cells = use.cells)
  expect_identical(SeuratObject::Layers(out), layers)
  expect_identical(colnames(out), use.cells)

  # only the layer covering all of the requested cells survives
  use.cells <- cells[10:15]
  covered <- vapply(
    layers,
    function(layer) {
      all(use.cells %in% SeuratObject::Cells(two.layers, layer = layer))
    },
    logical(1)
  )
  expect_length(which(covered), 1L)
  out <- subset_quietly(two.layers, cells = use.cells)
  expect_identical(SeuratObject::Layers(out), layers[covered])
  expect_identical(colnames(out), use.cells)
  expect_equal(nrow(out), length(features))
})
