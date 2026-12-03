# A portable Windows-budget simulation, without Riaz data or enrichment.
test_that("FULL rejects absolute paths before analysis admission", {
  project <- lisa_init_project(tempfile("full-budget-"))
  cfg <- yaml::read_yaml(file.path(project, "study.yml"))
  cfg$report$mode <- "full"
  cfg$pipeline$output_dir <- file.path(project, strrep("x", max(1, 100 - nchar(project))), "out")
  cfg$single_de <- cfg$single_de[1]
  cfg$contrasts <- NULL
  config <- file.path(project, "study.yml")
  yaml::write_yaml(cfg, config)
  check <- lisaR:::lisa_check_run_paths
  admitted <- FALSE
  testthat::local_mocked_bindings(
    lisa_check_run_paths = function(...) check(..., windows = TRUE),
    lisa_assert_config_dependencies = function(...) {
      admitted <<- TRUE
      stop("analysis admission reached")
    }, .package = "lisaR")
  expect_error(run_lisa(config), "LISA-PATH-001")
  expect_false(admitted)
  expect_false(dir.exists(cfg$pipeline$output_dir))
})

test_that("path errors identify the longest offending path, not the first", {
  paths <- paste0("D:/", c(strrep("a", 241), strrep("b", 250)))
  expect_error(lisaR:::lisa_assert_portable_path(paths, windows = TRUE),
    paste0("253 UTF-16.*", paths[2]), fixed = FALSE)
})


test_that("selected FULL budgets missing products before creating the output", {
  env <- new.env(parent = asNamespace("lisaR"))
  sys.source(system.file("scripts", "build_selected_LISA_report.R", package = "lisaR"), env)
  root <- tempfile("selected-budget-")
  dir.create(file.path(root, "config"), recursive = TRUE)
  de <- data.frame(analysis_id = "responders_vs_pd_on", expression_matrix_path = "matrix.tsv")
  cx <- data.frame(contrast_id = character(), output_id = character(),
    contrast_a = character(), contrast_b = character())
  env$selected_write(de, file.path(root, "config/de_index.tsv"))
  env$selected_write(cx, file.path(root, "config/contrast_index.tsv"))
  env$selected_write(data.frame(category_id = "ADHESION_JUNCTION_POLARITY"),
    file.path(root, "outputs/single_de/responders_vs_pd_on/collection_GOBP-C2/lisa_tables/A_GSEA_category_summary.tsv"))
  dir.create(file.path(root, "report_pages/evidence/responders_vs_pd_on"), recursive = TRUE)
  out <- paste0(root, "-output")
  check <- get0("lisa_check_selected_full_paths", asNamespace("lisaR"), inherits = FALSE)
  if (!is.null(check)) testthat::local_mocked_bindings(lisa_check_selected_full_paths = function(...)
    check(..., windows = TRUE), .package = "lisaR")
  expect_error(env$selected_main(c("--source-dir", root, "--output-dir", out,
    "--analyses", "responders_vs_pd_on", "--contrasts", "none",
    "--complete-missing", "true")), "LISA-PATH-001")
  expect_false(dir.exists(out))
})

test_that("FULL plan preserves member IDs and does not invent matrix products", {
  paths <- lisaR:::lisa_full_product_paths(
    data.frame(analysis_id = "A"), data.frame(), "GOBP-C2",
    data.frame(universe = "GOBP-C2", category_id = "CAT__ONE"),
    list(formats = c(png = TRUE)))
  expect_true("artifacts/A/GOBP-C2/member_gene_sets/CAT__ONE_recipe.R" %in% paths$report)
  expect_false(any(grepl("leading_edge_gene_heatmap", paths$work)))
})
