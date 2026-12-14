test_that("run_lisa_de converts numeric factor labels, not factor codes", {
  input <- data.frame(
    symbol = c("G1", "G2", "G3"),
    log2FoldChange = factor(c("2.5", "-1.25", "0.5")),
    stat = factor(c("6.2", "-3.1", "0.75")),
    pvalue = factor(c("0.001", "0.2", "0.8")),
    padj = factor(c("0.003", "0.25", "0.9")),
    stringsAsFactors = FALSE
  )

  standardized <- lisaR:::standardize_de_table(
    input,
    symbol_col = "symbol",
    rank_col = "stat",
    logfc_col = "log2FoldChange",
    pvalue_col = "pvalue",
    padj_col = "padj",
    gene_id_col = NULL
  )

  expect_equal(standardized$de$log2FoldChange, c(2.5, -1.25, 0.5))
  expect_equal(standardized$de$rank_value, c(6.2, -3.1, 0.75))
  expect_equal(standardized$de$pvalue, c(0.001, 0.2, 0.8))
  expect_equal(standardized$de$padj, c(0.003, 0.25, 0.9))
})

test_that("run_lisa and run_lisa_de use identical numeric factor semantics", {
  numeric_input <- data.frame(
    symbol = c("G1", "G2", "G3"),
    log2FoldChange = c(2.5, -1.25, 0.5),
    stat = c(6.2, -3.1, 0.75),
    pvalue = c(0.001, 0.2, 0.8),
    padj = c(0.003, 0.25, 0.9),
    stringsAsFactors = FALSE
  )
  factor_input <- numeric_input
  factor_input[] <- lapply(factor_input, function(x) factor(as.character(x)))

  run_lisa_result <- lisaR:::lisa_run_collect_de(
    de = factor_input,
    positive_direction = "higher in treated than control",
    method = "DESeq2",
    columns = NULL
  )[[1L]]
  run_lisa_de_result <- lisaR:::standardize_de_table(
    factor_input,
    symbol_col = "symbol",
    rank_col = "stat",
    logfc_col = "log2FoldChange",
    pvalue_col = "pvalue",
    padj_col = "padj",
    gene_id_col = NULL
  )$de

  expect_equal(run_lisa_result$data$log2FoldChange, run_lisa_de_result$log2FoldChange)
  expect_equal(run_lisa_result$data$rank_value, run_lisa_de_result$rank_value)
  expect_equal(run_lisa_result$data$pvalue, run_lisa_de_result$pvalue)
  expect_equal(run_lisa_result$data$padj, run_lisa_de_result$padj)
})

test_that("run_lisa_de rejects invalid p-values before enrichment", {
  input <- data.frame(
    symbol = c("G1", "G2"),
    log2FoldChange = c(1, -1),
    stat = c(2, -2),
    pvalue = c(0.01, 1.1),
    padj = c(0.02, 0.5)
  )
  expect_error(
    lisaR:::standardize_de_table(
      input, "symbol", "stat", "log2FoldChange", "padj", "pvalue", NULL
    ),
    "LISA-DE-INPUT-009"
  )

  input$pvalue <- c(0.01, 0.2)
  input$padj <- c(-0.1, 0.5)
  expect_error(
    lisaR:::standardize_de_table(
      input, "symbol", "stat", "log2FoldChange", "padj", "pvalue", NULL
    ),
    "LISA-DE-INPUT-009"
  )
})

test_that("run_lisa_de rejects malformed and infinite statistics", {
  malformed <- data.frame(
    symbol = c("G1", "G2"),
    log2FoldChange = c("1", "not-a-number"),
    stat = c("2", "-2"),
    pvalue = c("0.01", "0.2"),
    padj = c("0.02", "0.5"),
    stringsAsFactors = FALSE
  )
  expect_error(
    lisaR:::standardize_de_table(
      malformed, "symbol", "stat", "log2FoldChange", "padj", "pvalue", NULL
    ),
    "LISA-DE-INPUT-007"
  )

  infinite <- malformed
  infinite$log2FoldChange <- c("1", "Inf")
  expect_error(
    lisaR:::standardize_de_table(
      infinite, "symbol", "stat", "log2FoldChange", "padj", "pvalue", NULL
    ),
    "LISA-DE-INPUT-007"
  )

  logical_stat <- malformed
  logical_stat$log2FoldChange <- c(TRUE, FALSE)
  expect_error(
    lisaR:::standardize_de_table(
      logical_stat, "symbol", "stat", "log2FoldChange", "padj", "pvalue", NULL
    ),
    "LISA-DE-INPUT-007"
  )
})

test_that("run_lisa_de preserves optional statistics and permitted NA values", {
  input <- data.frame(
    symbol = c("G1", "G2"),
    log2FoldChange = c(NA_real_, 1.5),
    stat = factor(c("2.5", NA)),
    stringsAsFactors = FALSE
  )
  standardized <- lisaR:::standardize_de_table(
    input,
    symbol_col = "symbol",
    rank_col = "stat",
    logfc_col = "log2FoldChange",
    pvalue_col = NULL,
    padj_col = NULL,
    gene_id_col = NULL
  )

  expect_identical(standardized$de$symbol, "G1")
  expect_identical(standardized$de$rank_value, 2.5)
  expect_true(is.na(standardized$de$log2FoldChange))
  expect_true(all(is.na(standardized$de$pvalue)))
  expect_true(all(is.na(standardized$de$padj)))
})

test_that("public run_lisa_de gives numeric and factor inputs identical results", {
  resource <- function(file) {
    system.file("extdata", "quick-start", file, package = "lisaR", mustWork = TRUE)
  }
  input <- data.frame(
    symbol = paste0("GENE", sprintf("%02d", 1:12)),
    log2FoldChange = seq(2.5, -2.5, length.out = 12),
    stat = seq(6.2, -6.4, length.out = 12),
    pvalue = seq(0.001, 0.012, length.out = 12),
    padj = seq(0.002, 0.024, length.out = 12),
    stringsAsFactors = FALSE
  )
  factor_input <- input
  factor_input[c("log2FoldChange", "stat", "pvalue", "padj")] <-
    lapply(factor_input[c("log2FoldChange", "stat", "pvalue", "padj")],
           function(x) factor(as.character(x)))

  run_one <- function(data) {
    out <- lisaR::run_lisa_de(
      input = data, output_dir = tempfile("lisa-de-111-"),
      comparison_name = "check", species = "Homo sapiens",
      symbol_col = "symbol", rank_col = "stat",
      logfc_col = "log2FoldChange", pvalue_col = "pvalue",
      padj_col = "padj", universes = "GOBP-C2",
      lisa_dictionary = "sample",
      term2gene_path = resource("example_term2gene_v2_1.tsv"),
      lisa_dictionary_path = resource("example_dictionary_v3_0.tsv"),
      category_map_path = resource("example_category_map_v1_1.tsv"),
      export_formats = "tsv", plots = character(),
      outputs = c("tables", "qc"), run_ora = FALSE,
      run_gsea = FALSE, verbose = FALSE
    )
    utils::read.delim(
      file.path(out$output_dir, "inputs", "check_standardized_DE.tsv"),
      check.names = FALSE
    )
  }

  numeric <- run_one(input)
  factor <- run_one(factor_input)
  expect_identical(numeric$symbol, factor$symbol)
  expect_equal(numeric$log2FoldChange, factor$log2FoldChange)
  expect_equal(numeric$rank_value, factor$rank_value)
  expect_equal(numeric$pvalue, factor$pvalue)
  expect_equal(numeric$padj, factor$padj)
})

test_that("public run_lisa_de and run_lisa reject invalid padj before enrichment", {
  resource <- function(file) {
    system.file("extdata", "quick-start", file, package = "lisaR", mustWork = TRUE)
  }
  input <- data.frame(
    symbol = paste0("GENE", sprintf("%02d", 1:12)),
    log2FoldChange = seq(2.5, -2.5, length.out = 12),
    stat = seq(6.2, -6.4, length.out = 12),
    pvalue = seq(0.001, 0.012, length.out = 12),
    padj = seq(0.002, 0.024, length.out = 12),
    stringsAsFactors = FALSE
  )
  input$padj[[1L]] <- -0.1

  de_out <- tempfile("lisa-de-111-invalid-")
  expect_error(
    lisaR::run_lisa_de(
      input = input, output_dir = de_out, comparison_name = "check",
      species = "Homo sapiens", symbol_col = "symbol", rank_col = "stat",
      logfc_col = "log2FoldChange", pvalue_col = "pvalue",
      padj_col = "padj", universes = "GOBP-C2", lisa_dictionary = "sample",
      term2gene_path = resource("example_term2gene_v2_1.tsv"),
      lisa_dictionary_path = resource("example_dictionary_v3_0.tsv"),
      category_map_path = resource("example_category_map_v1_1.tsv"),
      export_formats = "tsv", run_ora = TRUE, run_gsea = TRUE,
      verbose = FALSE
    ),
    "LISA-DE-INPUT-009"
  )
  expect_false(file.exists(file.path(de_out, "enrichment", "check_GSEA_LISA_annotated.tsv")))

  run_out <- tempfile("lisa-run-111-invalid-")
  expect_error(
    lisaR::run_lisa(
      de = list(check = input), output_dir = run_out,
      method = "DESeq2", positive_direction = "higher in treated than control",
      species = "Homo sapiens", collections = "GOBP-C2", dry_run = TRUE
    ),
    "LISA-DE-INPUT-009"
  )
  expect_false(file.exists(run_out))
})
