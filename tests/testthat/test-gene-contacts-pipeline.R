contact_study <- function() {
  project <- lisa_init_project(tempfile("contact-study-"))
  path <- file.path(project, "study.yml")
  cfg <- yaml::read_yaml(path)
  cfg$collections <- list("GOBP-C2")
  cfg$single_de <- cfg$single_de[1L]
  cfg$contrasts <- NULL
  cfg$pipeline$workers <- 1L
  cfg$report$category_nes_variants <- list("clean")
  list(cfg = cfg, path = path, dir = project)
}

test_that("the optional block validates and adds only the requested unit products", {
  skip_if_not_installed("yaml")
  study <- contact_study()
  cfg <- study$cfg
  missing <- lisa_resolve_config(cfg, config_dir = study$dir)
  cfg$gene_contacts <- list(enabled = FALSE)
  off <- lisa_resolve_config(cfg, config_dir = study$dir)
  expect_identical(off$cfg, missing$cfg)
  expect_false(off$contract$gene_contacts$enabled)
  expect_identical(off$contract$gene_contacts$gene_order, "recurrence")
  expect_error(lisa_gene_contacts_config(list(unknown = TRUE)), "gene_contacts.unknown")
  expect_error(lisa_gene_contacts_config(list(enabled = "yes")), "gene_contacts.enabled")
  expect_error(lisa_gene_contacts_config(list(min_intersection = 0)), "min_intersection")
  cfg$gene_contacts <- list(enabled = TRUE, categories = "all", gene_order = "specificity")
  yaml::write_yaml(cfg, study$path)
  expect_true("gene_contacts" %in% plan_lisa_outputs(study$path)$products$product)
  on <- lisa_resolve_config(study$path)
  expect_identical(on$contract$gene_contacts$categories, "all")
  collections <- c("GOBP-C2", "HALLMARKS")
  stage <- lisa_pipeline_plan(on$de_index, collections = collections, gene_contacts = TRUE)
  expect_identical(stage$collections[stage$stage == "single_de_gene_contacts"], "GOBP-C2")
  expect_false("single_de_gene_contacts" %in% lisa_pipeline_plan(
    on$de_index, collections = collections)$stage)
  expect_error(lisa_gene_contacts_path("../escape", "GOBP-C2", "core"), "Unsafe")
})

test_that("Quick Start contacts integrate with the report, verification and Explore export", {
  skip_if_not_installed("yaml")
  skip_if_not(capabilities("cairo"))
  # The canonical pipeline verifies that its subprocesses load the same
  # installed code as the parent. A pkgload-only test run cannot do that.
  skip_if_not(file.exists(system.file("Meta/package.rds", package = "lisaR")),
    "requires an installed lisaR tree")
  study <- contact_study()
  cfg <- study$cfg
  cfg$gene_contacts <- list(enabled = TRUE, categories = "all")
  yaml::write_yaml(cfg, study$path)
  folder <- run_lisa(study$path)$output_dir
  expect_identical(verify_lisa_run(folder)$gate, "PASS")
  run <- file.path(folder, "run")
  unit <- lisa_gene_contacts_catalog(run)
  expect_equal(nrow(unit), 1L)
  expect_silent(lisa_verify_gene_contacts(run))
  assets <- file.path(unit$path, lisa_gene_contacts_required_files())
  expect_true(all(file.exists(file.path(run, assets))))
  expect_silent(lisa_assert_report_paths(assets))
  page <- file.path(run, "report_pages", "single_de.html")
  html <- paste(readLines(page, warn = FALSE), collapse = "\n")
  expect_match(html, "Gene contacts across categories", fixed = TRUE)
  expect_match(html, "Find a gene</a> and see where it appears.", fixed = TRUE)
  expect_false(grepl('"label":"Gene contacts"', html, fixed = TRUE))
  expect_lt(regexpr("LISA categories</h2>", html, fixed = TRUE)[[1L]],
    regexpr("Gene contacts across categories</h3>", html, fixed = TRUE)[[1L]])
  page_links <- grep("gene_contacts/", lisa_report_foundation_local_links(page), value = TRUE)
  expect_true(all(file.exists(file.path(dirname(page), sub("[?#].*$", "", page_links)))))
  expect_length(grep("[.]png$", page_links), 6L)
  card <- file.path(run, "report_pages", "evidence", unit$analysis_id, unit$collection, "index.html")
  card_links <- grep("gene_contacts/", lisa_report_foundation_local_links(card), value = TRUE)
  expect_true(all(file.exists(file.path(dirname(card), card_links))))
  expect_true(all(c("data.js", "modules.js", "viewer.js", "viewer.css") %in% basename(card_links)))
  expect_match(html, 'class="supercategory-link"', fixed = TRUE)
  expect_match(html, "#supercategory=", fixed = TRUE)
  shareable <- lisa_evidence_read(file.path(run, "shareable_report_manifest.tsv"))
  expect_true(all(assets %in% shareable$relative_path))
  gene_page <- file.path(run, "report_pages", "gene_evidence", "index.html")
  expect_true(any(grepl('"gene_contacts"', readLines(gene_page), fixed = TRUE)))
  expect_true(any(grepl('"gene_evidence"', readLines(file.path(run, unit$path, "assets", "data.js")), fixed = TRUE)))

  ws <- lisa_explore_open(folder, tempfile("contact-explore-"))
  expect_identical(ws$source_run, run)
  request <- lisa_figure_request("single_de", unit$collection, "gene_contacts", analysis_id = unit$analysis_id)
  expect_error(lisa_figure_request("single_de", unit$collection, "gene_contacts",
    category_id = "SYN_SIGNAL", analysis_id = unit$analysis_id), "collection-wide")
  expect_identical(lisa_explore_plan(ws, request)$state, "available")
  expect_error(lisa_explore_submit(ws, request, background = FALSE), "built in the study run")
  expect_true(all(assets %in% lisa_full_products_inventory_rows(run)$path))
  export <- tempfile("contact-export-")
  lisa_explore_export(ws, export)
  expect_true(all(file.exists(file.path(export, assets))))
  expect_true(all(file.exists(file.path(dirname(sub(run, export, card, fixed = TRUE)), card_links))))
  expect_false(any(vapply(lisa_explore_shiny_control_payload(ws, "test"), function(row)
    identical(row$product, "gene_contacts"), logical(1L))))
  expect_silent(lisa_assert_report_paths(assets))
  expect_identical(tools::md5sum(file.path(export, assets)) |> unname(),
    tools::md5sum(file.path(run, assets)) |> unname())
  # Re-sealing an outer run manifest must not bless a missing contact product.
  unlink(file.path(run, assets[[1L]]))
  inventory_seal <- lisa_run_manifest(run)
  write_lisa_tsv(inventory_seal, file.path(run, "run_manifest.tsv"))
  expect_true(any(startsWith(verify_lisa_run(folder)$findings, "gene_contacts_inventory_mismatch:")))
})
