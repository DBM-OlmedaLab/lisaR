# Empty biology must remain empty while presentation guards remain strict.
test_that("FULL paired products accept biological emptiness but not silent builders", {
  root <- tempfile("empty-paired-"); dir.create(file.path(root, "config"), recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  write <- lisaR:::write_lisa_tsv
  write(data.frame(analysis_id = character(), species = character()), file.path(root, "config/de_index.tsv"))
  row <- data.frame(contrast_id = "C", output_id = "O", contrast_a = "A", contrast_b = "B")
  write(row, file.path(root, "config/contrast_index.tsv"))
  dir.create(file.path(root, "outputs/category_contrasts/C_O/collection_TEST"), recursive = TRUE)
  gene <- file.path(root, "outputs/gene_level/contrasts/C/collection_TEST")
  # Run the real native builder, replacing only saved-evidence preparation with
  # a tiny synthetic empty family. All its product and receipt writes are real.
  builder <- new.env(parent = globalenv())
  # Sourced outside Rscript, the builder cannot find its own file name
  # (normalizePath(NA) warns); that warning only is muffled here.
  withCallingHandlers(
    sys.source(system.file("scripts/build_contrast_gene_level_product.R", package = "lisaR"), builder),
    warning = function(w) if (identical(conditionMessage(w), "path[1]=NA")) invokeRestart("muffleWarning"))
  builder$parse_args <- function(...) list(project_dir = root, contrast_id = "C", universe = "TEST",
    tables_only = FALSE, exact_product = "", top_categories = 0, top_genes_per_category = 28)
  builder$prepare_contrast_tables <- function(...) list(paired = data.frame(category_id = character()),
    summary = data.frame(category_id = character()))
  e <- new.env(parent = environment(lisaR:::lisa_complete_full_products))
  network <- new.env(parent = globalenv())
  sys.source(system.file("scripts/build_contrast_gene_category_network.R", package = "lisaR"), network)
  network$parse_args <- function(...) c(builder$parse_args(), list(paired_input = "", summary_input = "", variant = ""))
  e$system2 <- function(command, args, ...) {
    if (any(grepl("build_contrast_gene_category_network.R", args, fixed = TRUE))) {
      capture.output(network$main())
    } else capture.output(builder$main())
    0L
  }
  complete <- lisaR:::lisa_complete_full_products; environment(complete) <- e
  result <- complete(root, formats = "png", families = c("paired_gene_products", "gene_category_network"))
  expect_identical(result$status, rep("empty_with_evidence", 2L))
  expect_identical(result$n_files, rep(0L, 2L))
  expect_length(list.files(gene, pattern = "[.]png$", recursive = TRUE), 0L)
  receipt <- file.path(gene, "genes_paired_gene_products_empty.tsv")
  empty <- lisaR:::read_lisa_tsv(receipt)
  expect_identical(empty$status, "biologically_empty")
  expect_equal(empty$n_paired_gene_category_rows, 0)
  expect_equal(empty$n_categories, 0)
  report <- new.env(parent = globalenv())
  sys.source(system.file("scripts/build_LISA_report.R", package = "lisaR"), report)
  expect_identical(report$report_paired_gene_empty_state(gene, "O", "TEST", TRUE), "completed_empty")
  expect_identical(report$report_paired_gene_empty_state(gene, "O", "TEST", FALSE), "not_requested")
  # An invalid/nonempty receipt must not hide genuinely missing report layers.
  empty$n_paired_gene_category_rows <- empty$n_categories <- 1L
  write(empty, receipt)
  expect_identical(report$report_paired_gene_empty_state(gene, "O", "TEST", TRUE), "missing")
  # Neither exit 0 without an empty receipt, nor a failing renderer is accepted.
  unlink(file.path(root, "audit"), recursive = TRUE); unlink(receipt)
  expect_identical(report$report_paired_gene_empty_state(gene, "O", "TEST", TRUE), "missing")
  e$system2 <- function(...) 0L
  expect_error(complete(root, formats = "png", families = "paired_gene_products"), "no product or biological empty receipt")
  unlink(file.path(root, "audit"), recursive = TRUE)
  e$system2 <- function(...) 1L
  expect_error(complete(root, formats = "png", families = "paired_gene_products"), "FULL product failed")
})

test_that("support refresh accepts a category with no member rows without changing inference", {
  root <- tempfile("empty-support-"); origin <- file.path(root, "source"); out <- file.path(root, "new")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  family <- file.path(origin, "outputs/category_inference/A")
  collection <- file.path(origin, "outputs/single_de/A/collection_GOCC")
  for (p in c(family, file.path(collection, c("plots", "lisa_tables")), file.path(origin, "audit"))) dir.create(p, recursive = TRUE)
  x <- data.frame(analysis_id = "A", collection = "GOCC", category_id = "C", category_display_name = "Empty category",
    n_sets_evaluable = 0L, minimum_enriched_sets = NA_integer_, minimum_enriched_pct = NA_real_,
    n_sets_total = 1L, n_sets_missing_p = 1L, n_sets_not_eligible_or_absent = 0L, confidence_level = .95,
    category_p_adjusted = NA_real_, significant = FALSE, status = "not_evaluable", n_positive_NES = 0L,
    n_negative_NES = 0L, n_zero_NES = 0L, n_missing_NES = 0L)
  write <- lisaR:::lisa_write_inference_tsv
  write(x, file.path(family, "category_results.tsv"))
  write(x, file.path(collection, "lisa_tables/A_LISA_category_inference.tsv"))
  for (name in c("hypothesis_family.tsv", "raw_results.tsv", "method.json")) writeLines("unchanged", file.path(family, name))
  members <- data.frame(analysis_id = character(), collection = character(), category_id = character(), pathway = character(),
    NES = numeric(), pval = numeric(), hypothesis_id = character(), included_in_family = logical(), raw_p_available = logical())
  fig <- lisaR:::lisa_category_inference_source(x, members)
  write(fig, file.path(collection, "plots/A_LISA_category_inference_source.tsv"))
  manifest <- lisaR:::lisa_run_manifest(origin)
  lisaR:::write_lisa_tsv(manifest, file.path(origin, "run_manifest.tsv"))
  before <- vapply(file.path(origin, manifest$path), lisaR:::lisa_sha256_file, character(1))
  testthat::local_mocked_bindings(lisa_category_inference = function(...) stop("Must not recalculate"), .package = "lisaR")
  lisaR::refresh_lisa_support_grades(origin, out, plot_formats = character())
  expect_identical(vapply(file.path(origin, manifest$path), lisaR:::lisa_sha256_file, character(1)), before)
  refreshed <- lisaR:::read_lisa_tsv(file.path(out, "outputs/single_de/A/collection_GOCC/plots/A_LISA_category_inference_source.tsv"))
  expect_true(all(is.na(refreshed$pathway)))
  expect_equal(nrow(refreshed), 1L)
  for (name in c("hypothesis_family.tsv", "raw_results.tsv", "method.json")) expect_identical(
    lisaR:::lisa_sha256_file(file.path(family, name)), lisaR:::lisa_sha256_file(file.path(out, "outputs/category_inference/A", name)))
  y <- lisaR:::read_lisa_tsv(file.path(out, "outputs/category_inference/A/category_results.tsv"))
  expect_equal(y[names(x)], x, tolerance = 0)
  expect_true(lisaR:::lisa_finalize_support_grades_derivation(out))
})
