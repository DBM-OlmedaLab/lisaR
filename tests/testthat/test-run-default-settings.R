resolve_simple_settings <- function(...) {
  args <- list(collections = NULL, title = NULL, workers = NULL, dry_run = NULL,
    flags = list(), resources = NULL, pipeline = NULL, report = NULL)
  args[names(list(...))] <- list(...)
  do.call(lisaR:::lisa_run_resolve_settings, args)
}

test_that("direct settings cannot be silently overridden, even by equal values", {
  cases <- list(
    list(workers = 1L, pipeline = list(workers = 8L)),
    list(workers = 1L, pipeline = list(workers = 1L)),
    list(dry_run = TRUE, pipeline = list(dry_run = FALSE)),
    list(dry_run = TRUE, pipeline = list(dry_run = TRUE)),
    list(title = "Study", pipeline = list(report_title = "Other")),
    list(resources = "core", pipeline = list(dictionary_resource = "custom@1")),
    list(resources = list(dictionary = "custom@1"), pipeline = list(lisa_dictionary = "core")),
    list(resources = list(term2gene = "custom@1"), pipeline = list(term2gene_resource = "custom@1")),
    list(resources = list(category_map = "custom@1"), pipeline = list(category_map_resource = "custom@2")),
    list(flags = list(svg = FALSE), report = list(formats = list(svg = TRUE))))
  for (args in cases) expect_error(do.call(resolve_simple_settings, args), "LISA-RUN-ARGS-004")
  expect_error(resolve_simple_settings(pipeline = list(workers = 1, workers = 2)),
    "LISA-RUN-ARGS-017")
  expect_identical(resolve_simple_settings(dry_run = TRUE)$pipeline$dry_run, TRUE)
  expect_identical(resolve_simple_settings(pipeline = list(workers = 2L))$pipeline$workers, 2L)
  settings <- resolve_simple_settings(resources = "core", pipeline = list(workers = 2L))
  expect_identical(settings$pipeline$lisa_dictionary, "core")
})

test_that("a conflicting dry run is rejected before any project is created", {
  target <- tempfile("conflicting-run-")
  expect_error(run_lisa(de = "nonexistent.tsv", output_dir = target,
    species = "Homo sapiens", dry_run = TRUE, pipeline = list(dry_run = FALSE)),
    "LISA-RUN-ARGS-004")
  expect_false(dir.exists(target))
})

test_that("simple contact options validate before any destination is created", {
  target <- tempfile("invalid-contacts-")
  args <- list(de = "nonexistent.tsv", output_dir = target, species = "Homo sapiens")
  expect_error(run_lisa(config = list(gene_contacts = list(enabled = TRUE)),
    gene_contacts = FALSE), "LISA-RUN-ARGS-002.*gene_contacts")
  expect_error(run_lisa(config = list(contrasts = list()), contrast_direction = "all"),
    "LISA-RUN-ARGS-002.*contrast_direction")
  expect_error(do.call(run_lisa, c(args, list(contrast_direction = "all"))),
    "LISA-RUN-ARGS-013.*contrast_direction")
  expect_error(do.call(run_lisa, c(args, list(gene_contacts = list(TRUE)))),
    "LISA-CONFIG-TYPE-002.*gene_contacts")
  expect_error(do.call(run_lisa, c(args, list(gene_contacts = list(enabled = "yes")))),
    "LISA-CONFIG-BOOL-001.*gene_contacts.enabled")
  expect_error(do.call(run_lisa, c(args, list(gene_contacts = list(unknown = TRUE)))),
    "LISA-CONFIG-UNKNOWN-001.*gene_contacts.unknown")
  expect_error(do.call(run_lisa, c(args, list(gene_contacts = list(min_intersection = 0)))),
    "min_intersection")
  expect_false(file.exists(target))
})

test_that("simple contact options map to the generated study and run end to end", {
  skip_if_not_installed("yaml")
  skip_if_not(capabilities("cairo"))
  skip_if_not(file.exists(system.file("Meta/package.rds", package = "lisaR")),
    "requires an installed lisaR tree")
  project <- lisa_init_project(lisa_test_short_tempfile("simple-contacts-"))
  on.exit(lisa_test_cleanup_path(project), add = TRUE)
  cfg <- yaml::read_yaml(file.path(project, "study.yml"))
  args <- list(
    de = list(A = file.path(project, cfg$single_de[[1L]]$de_path)),
    species = "Homo sapiens", positive_direction = "Higher after treatment",
    collections = "GOBP-C2", workers = 1L, svg = FALSE, recipes = FALSE,
    resources = list(dictionary = cfg$pipeline$dictionary_resource,
      term2gene = cfg$pipeline$term2gene_resource,
      category_map = cfg$pipeline$category_map_resource),
    pipeline = cfg$pipeline[c("run_ora", "run_kegg_maps", "run_hallmarks",
      "sufficiency_action", "sufficiency_ignore_reason")],
    report = list(category_nes_variants = "clean")
  )
  run <- do.call(run_lisa, c(args, list(
    output_dir = file.path(project, "on"), gene_contacts = TRUE)))
  expect_identical(run$gate, "PASS")
  expect_identical(jsonlite::read_json(run$config_path)$gene_contacts, list(enabled = TRUE))
  expect_setequal(list.files(run$output_dir), c("report_index.html", "run"))
  expect_identical(run$report_index, file.path(run$output_dir, "report_index.html"))
  expect_true(all(file.exists(run$reports$path[run$reports$exists])))
  expect_identical(verify_lisa_run(run$output_dir)$gate, "PASS")
  private <- file.path(run$output_dir, "run")
  units <- lisa_gene_contacts_catalog(private)
  expect_identical(units$analysis_id, "A")
  expect_true(all(file.exists(file.path(private, units$path,
    lisa_gene_contacts_required_files()))))

  args$de$B <- file.path(project, cfg$single_de[[2L]]$de_path)
  args$contrast <- c("A", "B")
  cases <- list(TRUE, FALSE, list(categories = "all"),
    list(enabled = FALSE, categories = "all"), list(), NULL)
  expected <- list(list(enabled = TRUE), list(enabled = FALSE),
    list(categories = "all", enabled = TRUE), list(enabled = FALSE, categories = "all"),
    list(enabled = TRUE), NULL)
  directions <- c("same", "opposite", "all", "same", "opposite", NA_character_)
  for (i in seq_along(cases)) {
    direction <- if (is.na(directions[[i]])) NULL else directions[[i]]
    plan <- do.call(run_lisa, c(args, list(output_dir = file.path(project, paste0("plan", i)),
      dry_run = TRUE, gene_contacts = cases[[i]], contrast_direction = direction)))
    study <- jsonlite::read_json(plan$config_path)
    expect_identical(study$gene_contacts, expected[[i]])
    expect_identical(study$contrasts[[1L]]$expected_direction, direction)
  }
  target <- file.path(project, "invalid")
  expect_error(do.call(run_lisa, c(args, list(output_dir = target,
    contrast_direction = "both"))), "expected_direction must be all, same, or opposite")
  expect_false(file.exists(target))
})
