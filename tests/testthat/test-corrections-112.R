# Corrections of version 1.1.2. All inputs are synthetic.

resource_112 <- function(file) {
  system.file("extdata", "quick-start", file, package = "lisaR", mustWork = TRUE)
}

de_112 <- function() {
  lisaR:::read_lisa_tsv(system.file("examples", "quick-start", "data", "de_a.tsv",
    package = "lisaR", mustWork = TRUE))
}

run_de_112 <- function(input, ..., universes = "GOBP-C2") {
  args <- utils::modifyList(list(
    input = input, output_dir = tempfile("lisa-112-"), comparison_name = "check",
    universes = universes, lisa_dictionary = "sample",
    term2gene_path = resource_112("example_term2gene_v2_1.tsv"),
    lisa_dictionary_path = resource_112("example_dictionary_v3_0.tsv"),
    category_map_path = resource_112("example_category_map_v1_1.tsv"),
    export_formats = "tsv", outputs = c("tables", "qc"), verbose = FALSE
  ), list(...))
  do.call(lisaR::run_lisa_de, args)
}

standardize_112 <- function(de, rank_col = NULL, symbol_col = NULL, logfc_col = NULL) {
  lisaR:::standardize_de_table(de, symbol_col = symbol_col, rank_col = rank_col,
    logfc_col = logfc_col, padj_col = NULL, pvalue_col = NULL, gene_id_col = NULL)
}

study_112 <- function(edit_table = identity, edit_config = identity) {
  project <- lisaR::lisa_init_project(tempfile("lisa-112-study-"))
  path <- file.path(project, "study.yml")
  config <- yaml::read_yaml(path)
  config$pipeline$workers <- 1L
  config$collections <- list("GOBP-C2")
  config$report$formats <- list(png = FALSE, svg = FALSE, pdf = FALSE)
  config$report$category_evidence <- FALSE
  table_path <- file.path(project, config$single_de[[1L]]$de_path)
  utils::write.table(edit_table(lisaR:::read_lisa_tsv(table_path)), table_path,
    sep = "\t", quote = FALSE, row.names = FALSE)
  yaml::write_yaml(edit_config(config), path)
  path
}

test_that("the prepared ranking is used without naming it again", {
  de <- de_112()
  # A ranking that differs from the fold change, so using either one shows.
  de$own <- sign(de$log2FoldChange) * sqrt(rev(seq_len(nrow(de))))
  prepared <- lisaR::prepare_lisa_de_input(de, "DESeq2", columns = list(rank = "own"),
    positive_direction = "treated relative to control")$data
  std <- standardize_112(prepared)
  expect_identical(std$rank_mapping$source, "rank_value")
  expect_identical(std$rank_mapping$selection, "prepared_rank_value")
  expect_identical(std$de$rank_value, prepared$rank_value)

  implicit <- run_de_112(prepared)
  explicit <- run_de_112(prepared, rank_col = "rank_value")
  columns <- c("pathway", "ES", "NES", "pval", "padj", "leadingEdge")
  expect_identical(implicit$gsea[columns], explicit$gsea[columns])
  contract <- lisaR:::read_lisa_tsv(file.path(implicit$output_dir, "qc", "check_rank_contract.tsv"))
  expect_identical(contract$rank_column, "rank_value")
  expect_identical(contract$sign_check, "concordant")
  expect_match(contract$ranking_sha256, "^[0-9a-f]{64}$")
})

test_that("signed statistics keep their historical choice, order and values", {
  de <- de_112()
  std <- standardize_112(de)
  expect_identical(std$rank_mapping$source, "stat")
  expect_identical(std$rank_mapping$selection, "standard_statistic")
  expect_length(std$rank_mapping$warnings, 0L)
  expect_identical(lisaR:::make_rank_vector(std$de),
    sort(stats::setNames(de$stat, toupper(de$symbol)), decreasing = TRUE))
  de$stat <- NULL
  fallback <- standardize_112(de)
  expect_identical(fallback$rank_mapping$source, "log2FoldChange")
  expect_identical(fallback$rank_mapping$selection, "effect_size_fallback")
})

test_that("an ambiguous choice of ranking asks for the column", {
  de <- de_112()
  de$rank_value <- de$log2FoldChange
  expect_error(standardize_112(de), "LISA-DE-INPUT-014.*rank_value, stat")
  expect_identical(standardize_112(de, rank_col = "stat")$de$rank_value, de$stat)
  de$rank_value <- de$stat
  expect_identical(standardize_112(de)$rank_mapping$source, "stat")
  de$rank_value <- NULL
  de$t <- de$log2FoldChange
  several <- standardize_112(de)
  expect_identical(several$rank_mapping$source, "stat")
  expect_match(several$rank_mapping$warnings, "LISA-DE-INPUT-014.*'t'")
})

test_that("only identical rankings are taken as the same one", {
  # Differences far below any rounding still change the order, a sign or a tie.
  base <- data.frame(symbol = c("A", "B", "C", "D"), log2FoldChange = c(1, 1, -1, -1),
    stat = c(1, 1 + 1e-10, -1, -1.1), pvalue = 0.02, padj = 0.05)
  other <- list(order = c(1 + 1e-10, 1, -1, -1.1), tie = c(1, 1, -1, -1.1),
    missing = c(1, NA, -1, -1.1))
  for (case in names(other)) {
    de <- base
    de$rank_value <- other[[case]]
    expect_error(standardize_112(de), "LISA-DE-INPUT-014", info = case)
    expect_identical(standardize_112(de, rank_col = "stat")$de$rank_value, de$stat, info = case)
    expect_identical(standardize_112(de, rank_col = "rank_value")$de$rank_value,
      de$rank_value[!is.na(de$rank_value)], info = case)
  }
  sign <- transform(base, stat = c(1e-12, 1, -1, -2), rank_value = c(-1e-12, 1, -1, -2))
  expect_error(standardize_112(sign), "LISA-DE-INPUT-014")
  near <- transform(base, t = stat + c(0, 1e-12, 0, 0))
  expect_match(standardize_112(near)$rank_mapping$warnings, "LISA-DE-INPUT-014.*'t'")

  same <- lisaR:::lisa_same_ranking
  number <- lisaR:::lisa_rank_numeric
  expect_true(same(number(c(a = 2L, b = NA, c = -1L)), number(c("2", NA, "-1"))))
  expect_true(same(number(c(0.1, NA)), number(c(0.1, NaN))))
  expect_false(same(c(1, Inf), c(1, -Inf)))
  expect_false(same(c(1, Inf), c(1, NA)))
  whole <- transform(base, stat = c(2L, 1L, -1L, -2L), rank_value = c(2, 1, -1, -2))
  expect_identical(standardize_112(whole)$rank_mapping$source, "stat")
})

test_that("both entry points refuse the same column names", {
  # Every effect is positive, so only the name can reveal the statistic.
  de <- data.frame(symbol = paste0("G", 1:4), log2FoldChange = 1:4, stat = 1:4,
    pvalue = 0.02, padj = 0.05)
  prepare <- function(de, column) lisaR::prepare_lisa_de_input(de, "DESeq2",
    columns = list(rank = column), positive_direction = "treated relative to control")
  for (column in c("F", "f", "F.statistic", "F_stat", "LR", "lr", "lrt", "LRT", "Chisq", "chi.squared",
    "pval", "PVAL", "p_val", "P.Value", "PValue", "pvalue", "p_val_adj", "p.adjust", "padj", "adj.P.Val",
    "FDR", "fdr", "qvalue", "q.value", "NOM p-val", "FDR q-val", "FWER p-val")) {
    de[[column]] <- c(0.01, 0.02, 0.03, 0.04)
    expect_error(prepare(de, column), "LISA-DE-INPUT-005", info = column)
    expect_error(standardize_112(de, rank_col = column), "LISA-DE-INPUT-005", info = column)
  }
  for (column in c("t", "T", "z", "Z", "stat", "Wald", "score", "rank", "RANK", "rank_value", "lfc", "LFC",
    "logFC", "signed_sqrt_F", "signed_log10_p", "my_signed")) {
    de[[column]] <- c(4, 3, 2, 1)
    expect_identical(prepare(de, column)$data$rank_value, c(4, 3, 2, 1), info = column)
    expect_identical(standardize_112(de, rank_col = column)$de$rank_value, c(4, 3, 2, 1), info = column)
  }
  de$opposite <- -(1:4)
  expect_equal(lisaR::prepare_lisa_de_input(de, "DESeq2", columns = list(rank = "opposite"),
    positive_direction = "treated relative to control",
    rank_direction = "opposite_to_effect")$data$rank_value, 1:4)
})

test_that("statistics without a direction do not reach GSEA", {
  de <- de_112()
  de$F <- de$LR <- de$stat^2
  de$other <- de$stat^2
  for (column in c("F", "LR", "padj", "pvalue"))
    expect_error(standardize_112(de, rank_col = column), "LISA-DE-INPUT-005", info = column)
  expect_error(standardize_112(de, rank_col = "other"), "LISA-DE-INPUT-010")
  de$stat <- de$stat^2
  expect_error(standardize_112(de), "LISA-DE-INPUT-010.*unsigned")
  out <- tempfile("lisa-112-unsigned-")
  expect_error(run_de_112(de, output_dir = out), "LISA-DE-INPUT-010")
  expect_length(list.files(out, pattern = "_GSEA_", recursive = TRUE), 0L)
})

test_that("a DESeq2 likelihood-ratio statistic is identified by its metadata", {
  skip_if_not_installed("DESeq2")
  frame <- de_112()
  # Even when every effect is positive, so that signs cannot reveal it.
  frame$log2FoldChange <- abs(frame$log2FoldChange)
  frame$stat <- frame$stat^2
  rownames(frame) <- frame$symbol
  object <- DESeq2::DESeqResults(frame[c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")])
  metadata <- S4Vectors::mcols(object)
  metadata$description[names(object) == "stat"] <- "LRT statistic: '~ group' vs '~ 1'"
  S4Vectors::mcols(object) <- metadata
  de <- lisaR:::extract_de_table(object, "deseq2_results", NULL, NULL)
  expect_error(standardize_112(de, symbol_col = "rowname"), "LISA-DE-INPUT-005.*likelihood-ratio")
  expect_error(standardize_112(de, symbol_col = "rowname", rank_col = "stat"), "LISA-DE-INPUT-005")
  expect_identical(standardize_112(de, symbol_col = "rowname",
    rank_col = "log2FoldChange")$rank_mapping$source, "log2FoldChange")
})

test_that("one-sided tables are valid and partial discordance is reported", {
  de <- de_112()
  up <- de[de$log2FoldChange > 0, ]
  expect_length(standardize_112(up)$rank_mapping$warnings, 0L)
  de$stat[[1L]] <- -de$stat[[1L]]
  std <- standardize_112(de)
  expect_identical(std$rank_mapping$sign_check, "discordant")
  expect_identical(std$rank_mapping$n_discordant, 1L)
  expect_match(std$rank_mapping$warnings, "LISA-DE-INPUT-016.*1 of 40")
  expect_identical(std$de$rank_value, de$stat)

  only_rank <- data.frame(symbol = c("G1", "G2", "G3"), stat = c(3, 2, 1))
  expect_error(standardize_112(only_rank), "LISA-DE-INPUT-015")
  expect_match(standardize_112(only_rank, rank_col = "stat")$rank_mapping$warnings, "LISA-DE-INPUT-015")
})

test_that("ties are recorded and keep the input order", {
  de <- data.frame(symbol = paste0("G", 1:6), log2FoldChange = c(1, 1, 1, -1, -1, -2),
    stat = c(2, 2, 1, -1, -1, -3))
  std <- standardize_112(de)
  ranks <- lisaR:::make_rank_vector(std$de)
  expect_named(ranks, paste0("G", 1:6))
  contract <- lisaR:::lisa_rank_contract_table("x", std, ranks)
  expect_identical(c(contract$n_tied_genes, contract$n_tie_groups, contract$largest_tie_group), c(4L, 2L, 2L))
  swapped <- lisaR:::make_rank_vector(standardize_112(de[c(2, 1, 3:6), ])$de)
  expect_identical(names(swapped)[1:2], c("G2", "G1"))
  other <- lisaR:::lisa_rank_contract_table("x", std, swapped)
  expect_false(identical(contract$ranking_sha256, other$ranking_sha256))
})

test_that("a study checks its ranking before enrichment", {
  rank_only <- function(config) {
    config$pipeline$evidence_mode <- "rank_only"
    config$contrasts <- NULL
    config$single_de <- list(config$single_de[[1L]])
    config$single_de[[1L]][c("rank_col", "logfc_col", "pvalue_col", "padj_col")] <- NULL
    config
  }
  prepared <- study_112(function(x) data.frame(symbol = x$symbol, rank_value = x$stat), rank_only)
  result <- suppressMessages(lisaR::run_lisa(prepared))
  expect_identical(result$gate, "PASS")
  contract <- lisaR:::read_lisa_tsv(file.path(result$output_dir, "run", "rank_contract.tsv"))
  expect_identical(contract$rank_column, "rank_value")
  expect_identical(contract$sign_check, "not_verified_without_effect")

  missing <- study_112(function(x) data.frame(symbol = x$symbol, other = x$stat), rank_only)
  expect_error(suppressMessages(lisaR::run_lisa(missing)), "LISA-EVIDENCE-002")

  unsigned <- study_112(function(x) { x$stat <- x$stat^2; x })
  expect_error(suppressMessages(lisaR::run_lisa(unsigned)), "LISA-DE-INPUT-010.*analysis_id=response_a")
})

test_that("a failed collection is reported with its own cause", {
  status <- data.frame(analysis_id = "A", collection = "GOMF", status = "failed", message = "first cause")
  expect_error(lisaR:::lisa_assert_no_failed_stages(status), "analysis_id=A, collection=GOMF: first cause")
  pipeline <- paste(deparse(body(lisaR:::run_lisa_pipeline)), collapse = "\n")
  first <- regexpr("lisa_assert_no_failed_stages(single_status)", pipeline, fixed = TRUE)
  expect_true(first > 0L && first < regexpr("run_lisa_pipeline_post_lisa(", pipeline, fixed = TRUE))
})

test_that("objects with symbols in their row names run from start to end", {
  skip_if_not_installed("DESeq2")
  de <- de_112()
  frame <- de[c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  rownames(frame) <- de$symbol
  object <- DESeq2::DESeqResults(frame)
  table <- run_de_112(de)
  for (symbol_col in list(NULL, "rowname")) {
    result <- run_de_112(object, symbol_col = symbol_col)
    expect_identical(result$gsea[c("pathway", "NES", "padj")], table$gsea[c("pathway", "NES", "padj")])
  }
  # Default sequential row names are not identifiers.
  rownames(frame) <- NULL
  expect_error(run_de_112(DESeq2::DESeqResults(frame)), "Required DE column not found")
})

test_that("identifiers keep their exact text", {
  path <- tempfile(fileext = ".tsv")
  ids <- c("001", "1", "1e3", "T", "NA")
  lisaR:::write_lisa_tsv(data.frame(analysis_id = ids, symbol = c("001", "1", "1E3", "T", NA),
    output_id = "", value = 1:5), path)
  x <- lisaR:::read_lisa_tsv(path)
  expect_identical(x$analysis_id, ids)
  expect_identical(x$symbol, c("001", "1", "1E3", "T", ""))
  # A column without values is missing, not text.
  expect_identical(x$output_id, rep(NA, 5L))
  expect_identical(x$value, 1:5)
  expect_identical(unname(lisaR:::lisa_tsv_id_classes(path)), c("character", "character", "character", NA))
  # A missing gene symbol written as NA stays missing.
  writeLines(c("symbol\tcustom", "NA\t007"), path)
  expect_true(is.na(lisaR:::read_lisa_tsv(path)$symbol))
  writeLines(c("analysis_id\tvalue", "NA\t1"), path)
  expect_identical(lisaR:::read_lisa_tsv(path)$analysis_id, "NA")
  writeLines(c("symbol\tcustom", "NA\t007"), path)
  expect_identical(lisaR:::read_lisa_tsv(path)$custom, 7L)
  expect_identical(lisaR:::read_lisa_tsv(path, text_columns = "custom")$custom, "007")
})

test_that("an empty run identifier does not become the text NA", {
  path <- tempfile(fileext = ".tsv")
  x <- data.frame(analysis_id = c("001", "1", "T", "NA"), contrast_id = "", contrast_a = "",
    output_id = "", other = "")
  save <- function(x) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  save(x)
  for (pass in 1:3) {
    back <- lisaR:::read_lisa_tsv(path)
    expect_identical(back[c("analysis_id", "contrast_id", "contrast_a")],
      x[c("analysis_id", "contrast_id", "contrast_a")], info = pass)
    # Other columns without values are missing, as before.
    expect_identical(back$output_id, rep(NA, 4L), info = pass)
    expect_identical(back$other, rep(NA, 4L), info = pass)
    save(back)
  }
  x$contrast_id <- c("", "NA", "001", "")
  save(x)
  expect_identical(lisaR:::read_lisa_tsv(path)$contrast_id, x$contrast_id)
})

test_that("analyses 001 and 1 stay separate in a run and its contrast", {
  study <- study_112(edit_config = function(config) {
    config$single_de[[1L]]$analysis_id <- "001"
    config$single_de[[2L]]$analysis_id <- "1"
    config$contrasts <- list(config$contrasts[[1L]])
    config$contrasts[[1L]]$analysis_a <- "001"
    config$contrasts[[1L]]$analysis_b <- "1"
    config
  })
  result <- suppressMessages(lisaR::run_lisa(study))
  expect_identical(result$gate, "PASS")
  run <- file.path(result$output_dir, "run")
  status <- lisaR:::read_lisa_tsv(file.path(run, "single_de_status.tsv"))
  expect_setequal(status$analysis_id, c("001", "1"))
  expect_true(all(dir.exists(file.path(run, "outputs", "single_de", c("001", "1")))))
  expect_identical(lisaR:::read_lisa_tsv(file.path(run, "contrast_status.tsv"))$status, "completed")
})

test_that("a set with every ranked gene is kept and not tested", {
  ranks <- stats::setNames(20:1 - 10.5, paste0("G", 1:20))
  t2g <- rbind(
    data.frame(gs_name = "WHOLE", gene_symbol = names(ranks)),
    data.frame(gs_name = "PART", gene_symbol = names(ranks)[1:19]))
  t2g <- cbind(gs_collection = "X", gs_subcollection = "X", gs_exact_source = "", t2g)
  dictionary <- data.frame(gene_set_id = c("WHOLE", "PART"), category_id = "C")
  ledger <- lisaR:::build_lisa_gsea_ledger(t2g, dictionary, ranks, 10, 600, "GOBP-C2")
  rownames(ledger) <- ledger$pathway
  expect_identical(ledger["WHOLE", "gsea_eligibility_status"], "covers_whole_ranking")
  expect_false(ledger["WHOLE", "eligible_for_gsea"])
  expect_true(ledger["PART", "eligible_for_gsea"])
  skip_if_not_installed("fgsea")
  set.seed(1)
  sets <- split(t2g$gene_symbol, t2g$gs_name)
  tested <- suppressWarnings(lisaR:::run_fgsea_lisa(sets, ranks, 10, 600, 1, NULL, 0))
  done <- lisaR:::complete_lisa_gsea_results(tested, ledger)
  expect_identical(done$gsea_result_status[done$pathway == "WHOLE"], "covers_whole_ranking")
  expect_true(is.na(done$NES[done$pathway == "WHOLE"]))
  # Any other missing result still stops the analysis.
  expect_error(lisaR:::complete_lisa_gsea_results(tested[0, ], ledger), "LISA-GSEA-UNIVERSE-004")
})

test_that("saved evidence must prove that a set covered the ranking", {
  fail <- function(reason) stop(reason, call. = FALSE)
  row <- data.frame(category_id = "C", pathway = "WHOLE", NES = NA_real_, padj = NA_real_,
    eligible_for_gsea = FALSE, gsea_eligibility_status = "covers_whole_ranking",
    gsea_result_status = "covers_whole_ranking", source_gene_count = 20, ranked_gene_count = 20,
    ranking_gene_count = 20, min_gs_size = 10, max_gs_size = 600)
  check <- function(x) lisaR:::lisa_report_member_eligibility(x, fail)
  expect_true(check(row)$excluded)
  expect_error(check(transform(row, ranking_gene_count = 21)), "disagrees with recorded size bounds")
  expect_error(check(row[setdiff(names(row), "ranking_gene_count")]), "disagrees with recorded size bounds")
})

test_that("ORA directions are disjoint and the cutoff is validated", {
  de <- data.frame(symbol = paste0("G", 1:40), padj = 0.001,
    log2FoldChange = rep(c(0, 0.58, -0.58, 0.57), each = 10))
  t2g <- data.frame(gs_name = rep(c("ZERO", "UP", "DOWN"), each = 10), gene_symbol = paste0("G", 1:30))
  dictionary <- data.frame(universe = "X", gene_set_id = c("ZERO", "UP", "DOWN"), gene_set_name = "",
    source_id = "", category_id = "C", category_display_name = "C", tier = "", source_family = "")
  overlap <- function(cutoff) {
    x <- lisaR:::run_lisa_ora(de, t2g, dictionary, 0.05, cutoff)
    stats::setNames(x$overlap, paste(x$direction, x$pathway))
  }
  zero <- overlap(0)
  expect_identical(unname(zero[c("UP ZERO", "DOWN ZERO", "UP UP", "DOWN DOWN")]), c(0L, 0L, 10L, 10L))
  # The positive cutoff stays inclusive.
  expect_identical(unname(overlap(0.58)[c("UP UP", "DOWN DOWN")]), c(10L, 10L))
  for (bad in list(-0.1, NA_real_, Inf, c(0, 1), "0.5"))
    expect_error(lisaR:::run_lisa_ora(de, t2g, dictionary, 0.05, bad), "LISA-ORA-001")
})

test_that("values next to a cutoff keep their side when they are saved", {
  above <- function(x) x + 2^(floor(log2(x)) - 52)
  value <- c(0.05, above(0.05), 0.25, above(0.25), 1e-300, NA, 0.1)
  x <- data.frame(id = letters[1:7], padj = value, rank_value = value, note = 1 / 3)
  path <- tempfile(fileext = ".tsv")
  lisaR:::write_lisa_tsv(x, path)
  back <- lisaR:::read_lisa_tsv(path)
  expect_identical(back$padj, value)
  expect_identical(back$padj <= 0.05, value <= 0.05)
  expect_identical(back$padj <= 0.25, value <= 0.25)
  expect_false(anyDuplicated(back$rank_value) > 0L)
  # Values that 15 digits reproduce, and other columns, keep their text.
  lines <- strsplit(readLines(path), "\t", fixed = TRUE)
  expect_identical(vapply(lines[c(2, 4, 8)], `[[`, "", 2L), c("0.05", "0.25", "0.1"))
  expect_identical(lines[[2L]][[4L]], "0.333333333333333")
  lisaR:::write_lisa_tsv(data.frame(id = letters[1:7], q = value), path, exact_columns = "q")
  expect_identical(lisaR:::read_lisa_tsv(path)$q, value)
})

gene_level_112 <- function(padj, ora = NULL, cutoff = 0.25, nes = 1.5) {
  # Six genes in the leading edge of one gene set in each of six categories.
  genes <- paste0("GENE", 1:6)
  de <- data.frame(symbol = genes, log2FoldChange = 2, padj = 0.001)
  gsea <- data.frame(category_id = paste0("C", 1:6), category_display_name = paste("Category", 1:6),
    macrogroup_id = rep(c("M1", "M2"), 3), macrogroup_name = rep(c("One", "Two"), 3),
    pathway = paste0("SET", 1:6), padj = padj, NES = nes, leadingEdge = paste(genes, collapse = "/"))
  lisaR:::build_lisa_gene_level_tables(de, gsea, ora, tempfile("gene-level-112-"),
    analysis_id = "A", collection = "GOBP-C2", gsea_padj_cutoff = cutoff)
}

tiers_112 <- function(tables) {
  screen <- new.env()
  sys.source(system.file("scripts", "build_single_de_recurrent_gene_screen.R", package = "lisaR"), screen)
  screen$build_recurrent_summary(tables$gene_category, list(universe = "GOBP-C2", top_categories = 0,
    min_recurrent_categories = 3, min_high_categories = 5, min_high_macrogroups = 2, lfc_cutoff = 0.58))
}

test_that("recurrence without a significant gene set is never called support", {
  null <- gene_level_112(padj = 0.8)
  expect_identical(nrow(null$leading_edge), 36L)
  expect_identical(nrow(null$gene_category), 36L)
  expect_false(any(null$gene_category$enrichment_supported))
  expect_identical(null$category_summary$n_supporting_genes, rep(6L, 6L))
  expect_identical(null$category_summary$n_genes_enrichment_supported, rep(0L, 6L))
  screen <- tiers_112(null)
  expect_identical(screen$category_count, rep(6L, 6L))
  expect_identical(screen$supported_category_count, rep(0L, 6L))
  expect_identical(unique(screen$recurrent_support_tier), "recurrent_only")

  expect_identical(unique(tiers_112(gene_level_112(padj = 0.01))$recurrent_support_tier),
    "high_support_recurrent_candidate")
  # Three supported categories of six.
  expect_identical(unique(tiers_112(gene_level_112(padj = rep(c(0.01, 0.8), 3)))$recurrent_support_tier),
    "moderate_support_recurrent_candidate")
  # Two supported categories do not reach the recurrence threshold.
  expect_identical(unique(tiers_112(gene_level_112(padj = c(0.01, 0.01, rep(0.8, 4))))$recurrent_support_tier),
    "recurrent_only")
})

test_that("support uses the cutoff of the run, includes equality and needs both statistics", {
  padj <- c(0.05, 0.05 + 1e-12, 0.25, 0.25 + 1e-12, NA, 0.01)
  supported <- function(...) {
    x <- gene_level_112(padj = padj, ...)$gene_category
    vapply(paste0("C", 1:6), function(id) all(x$enrichment_supported[x$category_id == id]), logical(1), USE.NAMES = FALSE)
  }
  expect_identical(supported(cutoff = 0.05), c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(supported(cutoff = 0.25), c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(supported(cutoff = 0.25, nes = c(rep(1, 5), NA)), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("ORA support is counted apart from GSEA support", {
  ora <- data.frame(category_id = "C1", pathway = c("SET1", "ORASET"), direction = "UP",
    padj = c(0.2, 0.01), selected = c(FALSE, TRUE), genes = c("GENE1", "GENE2"))
  x <- gene_level_112(padj = 0.8, ora = ora)$gene_category
  one <- x[x$category_id == "C1", ]
  expect_false(one$enrichment_supported[one$symbol == "GENE1"])
  expect_true(one$ora_supported[one$symbol == "GENE2"])
  expect_false(any(one$gsea_supported))
})

test_that("gene-level support needs the recorded cutoff", {
  dir <- tempfile("cutoff-112-")
  dir.create(file.path(dir, "qc"), recursive = TRUE)
  expect_error(lisaR:::lisa_saved_gsea_cutoff(dir, "A"), "LISA-GENE-LEVEL-001")
  lisaR:::write_lisa_tsv(data.frame(gsea_padj_cutoff = 0.05), file.path(dir, "qc", "A_ranking_qc.tsv"))
  expect_identical(lisaR:::lisa_saved_gsea_cutoff(dir, "A"), 0.05)
  old <- gene_level_112(0.01)
  old$gene_category$gsea_supported <- NULL
  expect_error(tiers_112(old), "LISA-GENE-LEVEL-002")
})

test_that("contrast gene classes keep presence and support apart", {
  skip_if_not_installed("openxlsx")
  script <- system.file("scripts", "build_contrast_gene_level_product.R", package = "lisaR")
  product <- new.env()
  source_lines <- readLines(script)
  source_lines <- source_lines[!grepl("^script_(file|dir) <- ", source_lines)]
  eval(parse(text = source_lines), product)
  paired_for <- function(padj_a, padj_b) {
    side <- function(padj, label) product$aggregate_evidence(gene_level_112(padj)$gene_category, label)
    contrast <- data.frame(category_id = paste0("C", 1:6), contrast_a_label = "A", contrast_b_label = "B",
      direction_A = "up", direction_B = "up", direction_class = "same_direction", is_same_direction = TRUE,
      is_opposite_direction = FALSE, mean_NES_A = 1, mean_NES_B = 1, min_padj_A = padj_a, min_padj_B = padj_b,
      abs_delta_mean_NES = 0, mean_abs_NES = 1)
    paired <- product$build_paired_table(side(padj_a, "A"), side(padj_b, "B"), contrast,
      data.frame(contrast_id = "K", output_id = "K", contrast_a = "A", contrast_b = "B", label_a = "A", label_b = "B"))
    paired$universe <- "GOBP-C2"
    paired
  }
  none <- paired_for(0.8, 0.8)
  expect_identical(nrow(none), 36L)
  expect_identical(unique(none$contrast_gene_class), "shared_same_direction")
  expect_identical(unique(none$enrichment_support_class), "none")
  summary <- product$build_category_summary(none)
  expect_identical(unique(summary$interpretation_tag), "no_enrichment_supported_genes")
  expect_identical(summary$n_present_A, rep(6L, 6L))
  expect_identical(summary$n_supported_A, rep(0L, 6L))

  one_side <- paired_for(0.01, 0.8)
  expect_identical(unique(one_side$enrichment_support_class), "A_only")
  expect_identical(unique(product$build_category_summary(one_side)$interpretation_tag), "no_enrichment_supported_genes")
  both <- product$build_category_summary(paired_for(0.01, 0.01))
  expect_identical(unique(both$interpretation_tag), "conserved_category_with_shared_gene_support")
  expect_identical(product$support_note(c("none", "A_only", "both"), c(FALSE, FALSE, TRUE)), c(" [ns]", " [A]", ""))
})

test_that("gene pages carry literal routes that a portable export rewrites", {
  project <- tempfile("routes-112-")
  dir.create(file.path(project, "config"), recursive = TRUE)
  lisaR:::write_lisa_tsv(data.frame(contrast_id = "K", output_id = "OUT", analysis_a = "001", analysis_b = "1"),
    file.path(project, "config", "contrast_index.tsv"))
  evidence <- list(scopes = data.frame(analysis_id = c("001", "1"), collection = "GOBP-C2"))
  routes <- lisaR:::lisa_gene_evidence_routes(evidence, project)
  expect_identical(routes$evidence$href, c("../evidence/001/GOBP-C2/index.html", "../evidence/1/GOBP-C2/index.html"))
  expect_identical(routes$contrast_evidence$href, "../contrast_evidence/K_OUT/GOBP-C2/index.html")

  old <- c("report_pages/gene_evidence/index.html", "report_pages/evidence/001/GOBP-C2/index.html",
    "report_pages/contrast_evidence/K_OUT/GOBP-C2/index.html")
  new <- c("files/x/aaaa/index.html", "files/x/bbbb/index.html", "files/x/cccc/index.html")
  text <- as.character(jsonlite::toJSON(routes))
  Encoding(text) <- "bytes"
  exported <- lisaR:::lisa_export_rewrite_text(text, old[[1L]], new[[1L]],
    data.frame(old = old, new = new, moved = TRUE))$text
  moved <- jsonlite::fromJSON(exported)
  expect_identical(moved$evidence$href[[1L]], "../bbbb/index.html")
  expect_identical(moved$contrast_evidence$href, "../cccc/index.html")
  expect_identical(moved$contrast_evidence$scope, "K_OUT")

  expect_identical(lisaR:::lisa_contrast_page_scope("/r/report_pages/contrast_evidence/K_OUT/GOBP-C2", "GOBP-C2"), "K_OUT")
  expect_identical(lisaR:::lisa_contrast_page_scope("/r/other/K_OUT/GOBP-C2", "GOBP-C2"), "")
})

test_that("the gene viewer uses the routes of its page and never a missing one", {
  node <- Sys.which("node")
  skip_if(!nzchar(node))
  viewer <- readLines(system.file("gene-evidence", "viewer.js", package = "lisaR"), warn = FALSE)
  from <- grep("URL scope helpers: only fixed", viewer)
  to <- grep("End URL scope helpers", viewer)
  script <- tempfile(fileext = ".cjs")
  writeLines(c("const assert=require('node:assert');",
    "const data={metadata:{tier:'core'},routes:{evidence:[{scope:'A',collection:'C',href:'../bbbb/index.html'}],",
    "  contrast_evidence:[{scope:'K',collection:'C',href:'../cccc/index.html'}]}};",
    viewer[from:to],
    "assert.equal(reportRoute('evidence','A','C'),'../bbbb/index.html');",
    "assert.equal(reportRoute('evidence','A','OTHER'),'');",
    "const origin={scope:'K',contrast_id:'K',analysis_a:'A',analysis_b:'B',collection:'C',tier:'core',category_id:'X'};",
    "assert.ok(contrastReturnHref(origin,'G').startsWith('../cccc/index.html#contrast_id=K&'));",
    "assert.equal(contrastReturnHref({...origin,scope:'NONE'},'G'),'');",
    "delete data.routes;",
    "assert.equal(reportRoute('evidence','A','C'),'../evidence/A/C/index.html');"), script)
  status <- system2(node, script, stdout = TRUE, stderr = TRUE)
  expect_null(attr(status, "status"), info = paste(status, collapse = "\n"))
})

test_that("viewers keep page fragments and exports apart from the category", {
  read <- function(...) paste(readLines(system.file(..., package = "lisaR"), warn = FALSE), collapse = "\n")
  expect_match(read("report_assets", "lisa_shell.js"), "event.preventDefault();\n        if (!target.hasAttribute", fixed = TRUE)
  category <- read("category-evidence", "viewer.js")
  expect_match(category, "addEventListener('hashchange', followLocation)", fixed = TRUE)
  expect_match(category, "addEventListener('popstate', followLocation)", fixed = TRUE)
  expect_identical(lengths(regmatches(category, gregexpr("clearCategory\\(", category))), 4L)
  contrast <- read("contrast-evidence", "viewer.js")
  expect_match(contrast, "if(!pageFragment())fromHash();", fixed = TRUE)
  network <- read("gene-contacts", "viewer.js")
  expect_match(network, "'set_label', 'node_number', 'nes', 'gsea_padj', 'le_n'", fixed = TRUE)
})

test_that("back and forward restore the category of each address", {
  node <- Sys.which("node")
  skip_if(!nzchar(node))
  viewer <- readLines(system.file("category-evidence", "viewer.js", package = "lisaR"), warn = FALSE)
  block <- function(from, to) {
    first <- grep(from, viewer, fixed = TRUE)[[1L]]
    viewer[first:(first + grep(to, viewer[-seq_len(first)], fixed = TRUE)[[1L]])]
  }
  script <- tempfile(fileext = ".cjs")
  writeLines(c("const assert = require('node:assert');",
    # A page history: a fragment link fires popstate and hashchange. A move
    # between entries that differ in the query fires popstate only.
    "let entries, at, listeners, writes, blocked;",
    "const location = {get href() { return entries[at]; }, get search() { return new URL(entries[at]).search; },",
    "  get hash() { return new URL(entries[at]).hash; }};",
    "const history = {replaceState(state, title, url) { if (blocked) throw new Error('blocked');",
    "  writes++; entries[at] = new URL(url, entries[at]).href; }};",
    "const window = {addEventListener: (type, run) => { listeners[type] = run; }};",
    "const fire = both => { listeners.popstate(); if (both) listeners.hashchange(); };",
    "const go = hash => { entries.splice(at + 1); entries.push(new URL(hash, entries[at]).href); at++; fire(true); };",
    "const move = step => { const old = new URL(entries[at]); at += step; fire(old.search === location.search && old.hash !== location.hash); };",
    "function open(address, block = false) {",
    "  entries = ['file:///r/index.html' + address]; at = 0; listeners = {}; writes = 0; blocked = block;",
    "  const D = {metadata: {analysis_id: 'A', collection: 'C', tier: 'core'},",
    "    categories: ['ONE', 'TWO', 'a b/c'].map(category_id => ({category_id}))};",
    "  const nodes = {}, $ = id => nodes[id] = nodes[id] || {}, contacts = null, parents = new Map();",
    "  const document = {getElementById: id => ['matrix', 'category-products'].includes(id) ? {} : null};",
    "  let category = '', supercategory = '', shownUrl = '', selectedSet, selectedGene, setPage, genePage, tablePage, draws = 0;",
    "  const setContactView = () => {}, revealLinkedGene = () => {}, updateGeneLink = () => {}, syncShell = () => {};",
    "  const renderCategory = () => { draws++; }, clearCategory = () => { draws++; category = ''; $('scope-error').hidden = false; };",
    block("function pageFragment()", "Boolean(document.getElementById(id));"), "  }",
    block("function updateLocation()", "updateGeneLink(); syncShell();"), "  }",
    block("function loadHash()", "addEventListener('popstate'"),
    "  loadHash();",
    "  return {choose: id => { category = id; $('scope-error').hidden = true; updateLocation(); },",
    "    is: (id, drawn) => { assert.equal(category, id); assert.equal($('scope-error').hidden, id !== '');",
    "      if (drawn != null) assert.equal(draws, drawn); }};",
    "}",
    "let page = open(''); page.is('ONE', 1); page.choose('TWO');",
    "assert.equal(location.search + location.hash, '?category=TWO#category-TWO');",
    "go('#category-MISSING'); page.is('', 2); assert.ok(!location.search.includes('category'));",
    "for (let i = 0; i < 3; i++) { move(-1); page.is('TWO', 3 + 2 * i); move(1); page.is('', 4 + 2 * i); }",
    "assert.equal(entries.length, 2); move(-1);",
    "assert.equal(location.search + location.hash, '?category=TWO#category-TWO');",
    # The fragment has priority over the query of the previous category.
    "go('#category-ONE'); page.is('ONE'); go('#category-a%20b%2Fc'); page.is('a b/c');",
    "move(-1); page.is('ONE'); move(-1); page.is('TWO'); move(2); page.is('a b/c'); assert.equal(entries.length, 3);",
    # A choice made on an invalid address replaces that address only.
    "page = open('?category=TWO'); page.is('TWO'); go('#category-MISSING'); page.choose('ONE');",
    "move(-1); page.is('TWO'); move(1); page.is('ONE');",
    # In-page targets keep the category; going back to one restores its own.
    "page = open('?category=TWO#category-TWO'); go('#matrix'); page.is('TWO', 1);",
    "go('#category-MISSING'); page.is(''); move(-1); page.is('TWO'); move(-1); page.is('TWO');",
    "page = open(''); go('#category-MISSING'); go('#matrix'); page.is(''); move(-2); page.is('ONE');",
    # Direct links, and a viewer that does not allow changes of the address.
    "open('?category=TWO').is('TWO'); open('#category-TWO').is('TWO'); open('?category=ONE#category-TWO').is('TWO');",
    "open('?category=TWO#matrix').is('TWO'); open('?category=MISSING').is(''); open('?collection=OTHER&category=ONE').is('');",
    "page = open('?category=ONE', true); go('#category-TWO'); page.is('TWO'); move(-1); page.is('ONE'); assert.equal(writes, 0);"), script)
  status <- system2(node, script, stdout = TRUE, stderr = TRUE)
  expect_null(attr(status, "status"), info = paste(status, collapse = "\n"))
})

test_that("every reader keeps the valid identifier NA and leaves missing values missing", {
  path <- tempfile(fileext = ".tsv")
  writeLines(c("analysis_id\tanalysis_a\tanalysis_B\tcontrast_id\toutput_id\tlabel_a\tcontrast_a_label\tsymbol\tpathway\tpadj",
    paste(rep("NA", 10L), collapse = "\t"), "T\t001\t1\t1\t1\tNA\tT\tT\tP1\t0.1", strrep("\t", 9L)), path)
  script_reader <- function(script, name) {
    code <- parse(system.file("scripts", script, package = "lisaR"), keep.source = FALSE)
    at <- vapply(code, function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
      identical(x[[2L]], as.name(name)), logical(1L))
    eval(code[[which(at)]][[3L]], new.env(parent = globalenv()))
  }
  scripts <- basename(Filter(function(file) any(grepl("lisa_tsv_id_classes", readLines(file), fixed = TRUE)),
    list.files(system.file("scripts", package = "lisaR"), "^build_.*[.]R$", full.names = TRUE)))
  expect_true(all(c("build_LISA_report.R", "build_selected_LISA_report.R") %in% scripts))
  readers <- c(list(evidence = lisaR:::lisa_evidence_read, genes = lisaR:::lisa_gene_evidence_read,
    catalog = lisaR:::lisa_explore_read_catalog, tables = lisaR:::read_lisa_tsv),
    lapply(stats::setNames(nm = scripts), function(script)
      script_reader(script, if (script == "build_selected_LISA_report.R") "selected_read" else "read_tsv")))
  for (name in names(readers)) {
    x <- readers[[name]](path)
    expect_identical(x$analysis_id, c("NA", "T", ""), info = name)
    expect_identical(x$analysis_a, c("NA", "001", ""), info = name)
    expect_identical(x$analysis_B, c("NA", "1", ""), info = name)
    expect_identical(x$contrast_id, c("NA", "1", ""), info = name)
    expect_identical(x$output_id, c("NA", "1", ""), info = name)
    # The label of the second row is missing: its identifier is not NA.
    expect_identical(x$label_a, c("NA", NA, ""), info = name)
    expect_identical(x$contrast_a_label, c("NA", "T", ""), info = name)
    expect_identical(x$symbol, c(NA, "T", ""), info = name)
    expect_identical(x$pathway, c(NA, "P1", ""), info = name)
    expect_identical(suppressWarnings(as.numeric(x$padj)), c(NA, 0.1, NA), info = name)
  }
  # Evidence metadata and the selection of a report store them by row.
  writeLines(c("key\tvalue", "analysis_id\tNA", "analysis_a\t", "gsea_padj_cutoff\tNA", "contrasts\tNA",
    "collection\tC"), path)
  for (name in names(readers))
    expect_identical(readers[[name]](path)$value, c("NA", "", NA, "NA", "C"), info = name)
  # Without a contrast, output_id is the name of a gene.
  writeLines(c("original_id\toutput_id", "A\tNA", "B\tB"), path)
  expect_identical(lisaR:::read_lisa_tsv(path)$output_id, c(NA, "B"))
})

test_that("the owner NA is valid in the inventory of required figures", {
  run <- tempfile("lisa-112-owner-")
  audit <- file.path(run, "audit", "full_products")
  dir.create(audit, recursive = TRUE)
  check <- function(owner) {
    lisaR:::write_lisa_tsv(data.frame(owner = owner, collection = "GOBP-C2", family = "volcano",
      state = "completed_empty", path = "", sha256 = ""), file.path(audit, "required_family_inventory.tsv"))
    paths <- list.files(run, recursive = TRUE, include.dirs = TRUE, full.names = TRUE)
    lisaR:::lisa_rebase_full_receipts(run, data.frame(path = paths, isdir = dir.exists(paths)))
  }
  expect_no_error(check("NA"))
  expect_error(check(""), "LISA-RUN-009")
})

test_that("analyses and a contrast named NA or T give a complete report", {
  for (ids in list(c("NA", "T", "response"), c("T", "NA", "NA"))) {
    study <- study_112(edit_config = function(config) {
      for (i in 1:2) {
        config$single_de[[i]]$analysis_id <- ids[[i]]
        # Without a label, the identifier is the label.
        config$single_de[[i]]$label <- NULL
      }
      config$contrasts <- list(config$contrasts[[1L]])
      config$contrasts[[1L]]$contrast_id <- ids[[3L]]
      config$contrasts[[1L]]$analysis_a <- ids[[1L]]
      config$contrasts[[1L]]$analysis_b <- ids[[2L]]
      config$contrasts[[1L]]$contrast_label <- NULL
      config$report$category_evidence <- TRUE
      config$report$formats$png <- TRUE
      config$report$category_nes_variants <- list("clean")
      config
    })
    json <- file.path(dirname(study), "study.json")
    jsonlite::write_json(yaml::read_yaml(study), json, auto_unbox = TRUE, null = "null", digits = NA)
    result <- suppressMessages(lisaR::run_lisa(json))
    expect_identical(result$gate, "PASS")
    expect_identical(lisaR::verify_lisa_run(result$output_dir)$gate, "PASS")
    run <- file.path(result$output_dir, "run")
    expect_true(file.exists(file.path(run, "report_index.html")))
    exact <- function(path) utils::read.delim(path, quote = "", colClasses = "character",
      check.names = FALSE, na.strings = character())
    index <- exact(file.path(run, "config", "contrast_index.tsv"))
    expect_identical(unlist(index[c("analysis_a", "analysis_b", "contrast_id", "label_a", "label_b")],
      use.names = FALSE), ids[c(1L, 2L, 3L, 1L, 2L)])
    scope <- paste(index$contrast_id, index$output_id, sep = "_")
    page <- file.path(run, "report_pages", "contrast_evidence", scope, "GOBP-C2")
    expect_true(file.exists(file.path(page, "index.html")))
    metadata <- exact(file.path(page, "tables", "metadata.tsv"))
    expect_identical(metadata$value[match(c("analysis_a", "analysis_b", "analysis_label_a", "analysis_label_b"),
      metadata$key)], ids[c(1L, 2L, 1L, 2L)])
    for (id in ids[1:2]) {
      single <- file.path(run, "report_pages", "evidence", id, "GOBP-C2")
      expect_true(file.exists(file.path(single, "index.html")))
      metadata <- exact(file.path(single, "tables", "metadata.tsv"))
      expect_identical(metadata$value[metadata$key == "analysis_id"], id)
    }
  }
})

test_that("a selected report keeps the Gene contacts contract of its analyses only", {
  env <- new.env(parent = asNamespace("lisaR"))
  sys.source(system.file("scripts", "build_selected_LISA_report.R", package = "lisaR"), env)
  source <- tempfile("lisa-112-selected-")
  put <- function(path, text = "x") {
    dir.create(dirname(file.path(source, path)), recursive = TRUE, showWarnings = FALSE)
    writeLines(text, file.path(source, path))
  }
  ids <- c("NA", "001", "T", "1")
  units <- vapply(ids, lisaR:::lisa_gene_contacts_path, character(1L),
    collection = "GOBP-C2", tier = "custom")
  for (id in ids) {
    put(file.path("report_pages", "evidence", id, "GOBP-C2", "index.html"))
    for (file in lisaR:::lisa_gene_contacts_required_files()) put(file.path(units[[id]], file))
    put(file.path(units[[id]], "figures", "index.tsv"), c("figure\tsource", "a.png\ta_full_source.tsv.gz"))
  }
  put("config/de_index.tsv", c("analysis_id", ids))
  put("config/contrast_index.tsv", "")
  for (name in c("lisa_pipeline_metadata.tsv", "contract_manifest.tsv", "report_output_policy.tsv"))
    put(name, c("key\tvalue", "report_mode\tfull"))
  row <- function(stage, id, path) data.frame(artifact_id = paste(stage, id, sep = ":"), stage = stage,
    analysis_id = id, contrast_id = "", collection = "GOBP-C2", expectation = "required",
    witnesses = paste0("file:", path, "/index.html"))
  expected <- rbind(row("single_de_gene_contacts", ids, units), row("single_de_lisa", ids, "outputs"),
    row("root_html_report", "", "."))
  env$selected_write(expected, file.path(source, "expected_artifacts.tsv"))
  files <- list.files(source, recursive = TRUE)
  env$selected_write(data.frame(path = files, sha256 = vapply(file.path(source, files),
    env$selected_sha, character(1L))), file.path(source, "run_manifest.tsv"))
  build <- function(analyses) {
    out <- tempfile("lisa-112-selected-out-")
    utils::capture.output(env$selected_main(c("--source-dir", source, "--output-dir", out,
      "--analyses", analyses, "--contrasts", "none", "--assemble", "false")))
    out
  }
  exact <- function(path) utils::read.delim(path, quote = "", colClasses = "character",
    check.names = FALSE, na.strings = character())
  for (selected in list("NA", c("T", "001"))) {
    out <- build(paste(selected, collapse = ","))
    expect_true(file.exists(file.path(out, "expected_artifacts.tsv")))
    catalog <- lisaR:::lisa_gene_contacts_catalog(out)
    expect_setequal(catalog$analysis_id, selected)
    expect_setequal(catalog$path, units[selected])
    # Saved rows, unchanged; no other product and no other analysis.
    saved <- expected[expected$stage == "single_de_gene_contacts" & expected$analysis_id %in% selected, ]
    expect_identical(as.list(exact(file.path(out, "expected_artifacts.tsv"))), as.list(saved))
  }
  # An incomplete product and a contract that the run did not record are refused.
  unlink(file.path(source, units[["1"]], "assets", "viewer.css"))
  expect_error(build("1"), "Gene contacts product is incomplete")
  cat("\n", file = file.path(source, "expected_artifacts.tsv"), append = TRUE)
  expect_error(build("NA"), "product contract fails its original manifest")
})
