test_that("the contrast gene layout scopes products by exact ID and collection", {
  root <- withr::local_tempdir()
  id <- "response_separation_by_time"
  row <- data.frame(contrast_id = id, output_id = id)
  layout <- lisaR:::lisa_contrast_gene_layout
  current <- layout(row, "PATHWAYS", root)
  expect_identical(current$relative, file.path("outputs/gene_level/contrasts", id, "collection_PATHWAYS"))
  expect_false(grepl(id, current$prefix, fixed = TRUE))
  expect_false(identical(current, layout(row, "GOBP-C2", root)))

  # A contrast's scientific ID can be another contrast's historical directory
  # name. Distinct namespaces must not redirect either contrast to the other.
  previous <- file.path("outputs/gene_level/category_contrasts", paste(id, id, sep = "_"))
  dir.create(file.path(root, previous), recursive = TRUE)
  old <- layout(row, "PATHWAYS", root)
  expect_identical(old$relative, file.path(previous, "collection_PATHWAYS"))
  expect_identical(old$prefix, paste0(id, "_PATHWAYS_contrast_gene_level"))
  other <- data.frame(contrast_id = paste(id, id, sep = "_"), output_id = "different")
  expect_identical(layout(other, "PATHWAYS", root)$relative,
    file.path("outputs/gene_level/contrasts", other$contrast_id, "collection_PATHWAYS"))

  report <- new.env(parent = globalenv())
  sys.source(system.file("scripts/build_LISA_report.R", package = "lisaR"), report)
  expect_identical(report$report_contrast_gene_dir(root, basename(previous), row, "PATHWAYS"),
    file.path(root, old$relative))
  dir.create(file.path(root, current$relative), recursive = TRUE)
  expect_error(layout(row, "PATHWAYS", root), "two gene-product directories")
})
