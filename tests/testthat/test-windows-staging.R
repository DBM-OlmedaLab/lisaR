test_that("contrast scratch does not repeat scientific IDs before canonical paths", {
  ws <- list(root = paste0("C:/", strrep("x", 17L)))
  a <- lisaR:::lisa_explore_contrast_work_root(ws, "response_a_vs_b_response_profiles", "GOBP-C2")
  expect_identical(dirname(a), dirname(ws$root))
  expect_match(basename(a), "^\\.[0-9a-f]{12}$")
  expect_identical(a, lisaR:::lisa_explore_contrast_work_root(ws,
    "response_a_vs_b_response_profiles", "GOBP-C2"))
  expect_false(identical(a, lisaR:::lisa_explore_contrast_work_root(ws,
    "response_a_vs_b_response_profiles", "GOCC")))
  # The derivative is longer than the first staged canonical input.
  relative <- "outputs/gene_level/category_contrasts/response_a_vs_b_response_profiles/collection_GOBP-C2/response_profiles_GOBP-C2_contrast_gene_level_contrast_category_gene_summary.tsv"
  ws$root <- "D:/example-study/check/tmp/Rtmp123456/lisa-workspace-123456789abc"
  a <- lisaR:::lisa_explore_contrast_work_root(ws, "response_a_vs_b_response_profiles", "GOBP-C2")
  expect_no_error(lisaR:::lisa_assert_portable_path(file.path(a, relative), windows = TRUE))
  # Longest Riaz table-only derivative under a20-character project parent.
  ws$root <- file.path(paste0("C:/", strrep("x",17L)), "workspace")
  scratch <- lisaR:::lisa_explore_preparation_work_root(ws, "contrast", "long", "PATHWAYS")
  expect_equal(nchar(scratch), 34L)
  expect_no_error(lisaR:::lisa_assert_portable_path(file.path(scratch, strrep("z",205L)), windows=TRUE))
  expect_false(identical(scratch, lisaR:::lisa_explore_preparation_work_root(ws, "kegg", "long", "PATHWAYS")))
  expect_error(lisaR:::lisa_assert_portable_path(paste(rep("x", 241L), collapse = ""), windows = TRUE), "LISA-PATH-001")
})
