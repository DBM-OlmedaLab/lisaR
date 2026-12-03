test_that("vignette sources and figure semantics are discoverable", {
  retained <- c("get-started", "riaz-example", "cptac-example", "your-own-results", "read-explore-share", "how-lisar-summarises", "dictionaries", "troubleshooting", "licence-citation")
  for (name in retained) {
    expect_true(file.exists(vignette_source_path(name)))
    chunks <- vignette_r_chunks(name)
    expect_gt(length(chunks), 0L)
    for (code in chunks) expect_no_error(parse(text = code))
    expect_match(read_vignette_source(name), "VignetteEngine{knitr::rmarkdown}",
                 fixed = TRUE)
  }

  semantics_path <- system.file("semantics", "figure-semantics.tsv", package = "lisaR")
  expect_true(file.exists(semantics_path))
  semantics <- utils::read.delim(semantics_path, sep = "\t", check.names = FALSE)
  expect_true(all(c("figure_type", "x_encoding", "y_encoding",
    "colour_encoding", "source_fields", "interpretation_limit") %in% names(semantics)))
  expect_setequal(semantics$figure_type, c("standard_lisa_overview",
    "lisa_category_gene_sets", "ora_category_bar", "lisa_dumbbell",
    "volcano_overlay", "gene_card", "contrast_gene_card",
    "leading_edge_heatmap", "contrast_heatmap", "network", "kegg_single",
    "kegg_contrast"))
  expect_false(any(!nzchar(semantics$interpretation_limit)))
})
