test_that("finished report budget is enforced on every operating system", {
  expect_invisible(lisaR:::lisa_assert_report_paths(strrep("x", 200)))
  expect_error(lisaR:::lisa_assert_report_paths(strrep("x", 201)),
    "LISA-PATH-003.*report would not open on Windows.*Shorten analysis or contrast names")
  expect_error(lisaR:::lisa_assert_report_paths(strrep("\U0001F600", 101)), "202 UTF-16")
})

test_that("only Windows FULL scratch paths use short family folders", {
  root <- "/tmp/report"
  paths <- c("outputs/gene_level/single_de/A/collection_PATHWAYS/leading_edge_gene_heatmaps/A_PATHWAYS_gene_level_CAT_leading_edge_gene_heatmap_matrix.tsv",
    "outputs/gene_level/single_de/A/collection_PATHWAYS/category_gene_cards/CAT_category_gene_card.png")
  expect_identical(lisaR:::lisa_full_work_path(root, windows = FALSE), file.path(root, "full_work"))
  expect_identical(lisaR:::lisa_full_staged_paths(paths, windows = FALSE), paths)
  expect_identical(lisaR:::lisa_full_staged_paths(paths, windows = TRUE),
    file.path(c("h", "g"), basename(paths)))
  expect_identical(dirname(lisaR:::lisa_full_work_path(root, windows = TRUE)), dirname(root))
  expect_match(basename(lisaR:::lisa_full_work_path(root, windows = TRUE)), "^[.]lf-[a-f0-9]{12}$")
})

test_that("relative admission stops before analysis even on Linux", {
  project <- lisa_init_project(tempfile("relative-budget-"))
  cfg <- yaml::read_yaml(file.path(project, "study.yml"))
  cfg$single_de <- cfg$single_de[1]
  cfg$single_de[[1]]$analysis_id <- strrep("long", 35)
  cfg$contrasts <- NULL
  config <- file.path(project, "study.yml")
  yaml::write_yaml(cfg, config)
  admitted <- FALSE
  testthat::local_mocked_bindings(lisa_assert_config_dependencies = function(...) {
    admitted <<- TRUE
    stop("analysis admission reached")
  }, .package = "lisaR")
  expect_error(run_lisa(config), "LISA-PATH-003")
  expect_false(admitted)
})

test_that("short family scratch is not reused across FULL owners", {
  work <- tempfile("full-short-"); report <- tempfile("full-final-")
  dir.create(work); dir.create(report)
  old <- options(lisaR.short_full_products = TRUE, lisaR.run_root = report)
  on.exit(options(old), add = TRUE)
  testthat::local_mocked_bindings(lisa_extension_stage_files = function(...) {
    dir.create(file.path(work, "g"))
    writeLines("owner-specific", file.path(work, "g", "CAT.png"))
  }, .package = "lisaR")
  unit <- data.frame(unit_type = "single_de", analysis_id = "A",
    collection = "PATHWAYS", category_id = "CAT", product = "none")
  plan <- list(report = list(formats = c(png = TRUE)))
  for (i in 1:2) {
    expect_invisible(lisaR:::lisa_extension_render_unit(unit, plan, work, report, "", NULL))
    expect_false(dir.exists(file.path(work, "g")))
  }
  dir.create(file.path(work, "g"))
  expect_error(lisaR:::lisa_extension_render_unit(unit, plan, work, report, "", NULL),
    "LISA-FULL-004")
  expect_true(dir.exists(file.path(work, "g")))
})

test_that("FULL heatmaps and contrast cards have uniform short family names", {
  de <- data.frame(analysis_id = "A", expression_matrix = "matrix.tsv")
  # Use a declared matrix column from the execution contract.
  de[[lisaR:::lisa_extension_matrix_columns()[1]]] <- "matrix.tsv"
  cx <- data.frame(contrast_id = "C", output_id = "B")
  dictionary <- data.frame(universe = "PATHWAYS", category_id = "CAT")
  p <- lisaR:::lisa_full_product_paths(de, cx, "PATHWAYS", dictionary,
    list(formats = c(png = TRUE, svg = TRUE, pdf = TRUE)))
  heat <- p$work[grepl("leading_edge_gene_heatmap", p$work)]
  expect_true(any(grepl("/PATHWAYS_gene_level_CAT_leading_edge_gene_heatmap_matrix.tsv$", heat)))
  expect_false(any(grepl("/A_PATHWAYS_gene_level_", heat)))
  expect_true(any(grepl("/01_CAT_card.png$", p$completion)))
  expect_false(any(grepl("_contrast_category_card[.]", p$completion)))
  expect_setequal(basename(p$report[grepl("/heatmap/", p$report)]),
    basename(heat[grepl("_zscore[.]|_matrix[.]|_recipe[.]", heat)]))
  expect_identical(lisaR:::lisa_scientific_report_classify("", "figure",
    "contrast_category_cards/01_CAT_card.png"), "contrast_gene_cards")
})

test_that("native heatmap builder drops only the redundant analysis prefix", {
  script <- system.file("scripts", "build_single_de_leading_edge_gene_heatmaps.R", package = "lisaR")
  builder <- new.env(parent = globalenv())
  builder$commandArgs <- function(trailingOnly = FALSE) paste0("--file=", script)
  sys.source(script, builder)
  root <- tempfile("heatmap-name-")
  paths <- builder$paths_for(root, "ANALYSIS", "PATHWAYS")
  expect_identical(paths$prefix, "PATHWAYS_gene_level")
  expect_identical(paths$gene_dir, file.path(root, "outputs", "gene_level",
    "single_de", "ANALYSIS", "collection_PATHWAYS"))
})

test_that("native exact contrast cards use the same short family stem", {
  script <- system.file("scripts", "build_contrast_gene_level_product.R", package = "lisaR")
  builder <- new.env(parent = globalenv())
  builder$commandArgs <- function(trailingOnly = FALSE) paste0("--file=", script)
  sys.source(script, builder)
  root <- tempfile("card-name-")
  builder$plot_category_card <- function(df, out_png, out_pdf, cfg) {
    writeLines("marker", out_png); writeLines("marker", out_pdf); TRUE
  }
  builder$write_card_contract <- function(...) invisible(NULL)
  cfg <- list(category_id = "CAT", top_genes_per_category = 28L)
  paired <- data.frame(category_id = "CAT", category_display_name = "Category", symbol = "GENE")
  index <- builder$exact_gene_card(cfg, paired, data.frame(category_id = "CAT"),
    list(cards_dir = file.path(root, "contrast_category_cards")))
  expect_identical(basename(index$output_png), "01_CAT_card.png")
  expect_identical(basename(index$output_pdf), "01_CAT_card.pdf")
  expect_true(all(file.exists(c(index$output_png, index$output_pdf))))
  expect_identical(index$category_id, "CAT")
})


test_that("short contrast card names retain their scientific report family", {
  expect_identical(lisaR:::lisa_scientific_report_classify("contrast_gene_card", "figure",
    "artifacts/contrasts/C/PATHWAYS/contrast_gene_card/01_CAT_card.png"), "contrast_gene_cards")
  script <- system.file("scripts", "build_LISA_report.R", package = "lisaR")
  report <- new.env(parent = globalenv())
  sys.source(script, report)
  expect_identical(report$figure_type_for_path(
    "artifacts/contrasts/C/PATHWAYS/contrast_gene_card/01_CAT_card.png"), "contrast_gene_card")
})

test_that("selected report checks reused paths even without completion", {
  script <- system.file("scripts", "build_selected_LISA_report.R", package = "lisaR")
  builder <- new.env(parent = asNamespace("lisaR")); sys.source(script, builder)
  root <- tempfile("selected-reused-")
  dir.create(file.path(root, "config"), recursive = TRUE)
  builder$selected_write(data.frame(analysis_id = "A"), file.path(root, "config", "de_index.tsv"))
  builder$selected_write(data.frame(contrast_id = character(), output_id = character(),
    contrast_a = character(), contrast_b = character()), file.path(root, "config", "contrast_index.tsv"))
  tables <- file.path(root, "outputs", "single_de", "A", "collection_PATHWAYS")
  dir.create(tables, recursive = TRUE)
  writeLines("saved", file.path(tables, paste0(strrep("x", 180), ".tsv")))
  dir.create(file.path(root, "report_pages", "evidence", "A"), recursive = TRUE)
  out <- paste0(root, "-copy")
  expect_error(builder$selected_main(c("--source-dir", root, "--output-dir", out,
    "--analyses", "A", "--contrasts", "none", "--complete-missing", "false",
    "--plan-only", "true")), "LISA-PATH-003")
  expect_false(dir.exists(out))
  expect_true(file.exists(file.path(tables, paste0(strrep("x", 180), ".tsv"))))
})

test_that("a finished report cannot publish an unplanned over-budget file", {
  stage <- tempfile("report-budget-stage-"); destination <- paste0(stage, "-final")
  folder <- file.path(stage, strrep("d", 30))
  dir.create(folder, recursive = TRUE)
  writeLines("<html>Report</html>", file.path(stage, "report_index.html"))
  writeLines("saved", file.path(folder, paste0(strrep("f", 180), ".tsv")))
  expect_error(lisaR:::lisa_promote_managed_directory(stage, destination), "LISA-PATH-003")
  expect_false(dir.exists(destination))
  expect_true(file.exists(file.path(stage, "report_index.html")))
})
