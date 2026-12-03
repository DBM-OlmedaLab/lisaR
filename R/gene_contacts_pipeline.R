# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Resolve the optional gene_contacts configuration block
#'
#' Set enabled to TRUE to build gene contacts for each non-HALLMARKS
#' single-DE unit. Set similarity and cut parameters control the modules;
#' categories selects significant or all categories. Gene order controls the
#' viewer's initial table; the matrix shows the share supported by distinct sets.
#' @noRd
lisa_gene_contacts_config <- function(x = list(), strict = TRUE) {
  defaults <- lisa_gene_contacts_params()
  # The seed is recorded by the calculation but is not a study setting.
  keys <- c("enabled", setdiff(names(defaults), "seed"))
  lisa_config_assert_object(x, "gene_contacts")
  if (isTRUE(strict)) lisa_config_assert_known_keys(x, keys, "gene_contacts")
  enabled <- if ("enabled" %in% names(x)) lisa_config_bool(x$enabled, "gene_contacts.enabled") else FALSE
  params <- x[intersect(setdiff(keys, "enabled"), names(x))]
  c(list(enabled = enabled), do.call(lisa_gene_contacts_params, params)[setdiff(names(defaults), "seed")])
}

lisa_gene_contacts_path <- function(analysis_id, collection, tier) {
  file.path("outputs", "single_de", lisa_safe_id(analysis_id, "analysis_id"),
    paste0("collection_", lisa_safe_id(collection, "collection")),
    "gene_contacts", lisa_safe_id(tier, "tier"))
}

lisa_gene_contacts_required_files <- function(root = NULL) {
  tables <- names(lisa_gene_contacts_tables())
  directions <- c("pos", "neg")
  regular <- as.vector(outer(c("gene_recurrence", "gene_specificity", "category_contacts",
    "modules_category", "modules_supercategory"), directions, paste, sep = "_"))
  extended <- paste0(regular[startsWith(regular, "modules_")], "_full")
  previews <- c(paste0("gene_recurrence_", directions), paste0("gene_specificity_", directions),
    paste0("category_contacts_", rep(directions, each = 2L), c("_sim", "_super")),
    paste0(regular[startsWith(regular, "modules_")], "_01"))
  extended_previews <- file.path("figures", paste0(extended, ".png"))
  files <- c("index.html", file.path("assets", c("viewer.css", "viewer.js", "lisa_shell.css",
    "lisa_pastel.css", "lisa-mark.svg", "data.js", "modules.js")),
    file.path("tables", paste0(tables, ".tsv",
      ifelse(tables %in% c("pairs", "pair_genes", "core", "cell_genes", "witness"), ".gz", ""))),
    file.path("figures", c("index.tsv", paste0(c(regular, extended), ".pdf"),
      paste0(regular, "_source.tsv"), paste0(extended, "_source.tsv.gz"), paste0(previews, ".png"))),
    extended_previews)
  if (!is.null(root)) {
    # Older saved products had PDF-only extended families. Their index
    # identifies exactly which previews were published, including none.
    index <- read_lisa_tsv(file.path(root, "figures", "index.tsv"))
    if (!any(endsWith(index$source, "_full_source.tsv.gz")) &&
        !any(basename(extended_previews) %in% index$figure))
      files <- setdiff(files, extended_previews)
    base <- file.path(root, files)
    resolved <- lisa_contact_tsv_path(base)
    files[resolved != base] <- file.path(dirname(files[resolved != base]), basename(resolved[resolved != base]))
  }
  files
}

# A saved product is a unit (not a category). Use the expected-artifact
# contract as its catalogue; an unrelated HTML file is never a viewer.
lisa_gene_contacts_catalog <- function(run_dir) {
  result <- data.frame(analysis_id = character(), collection = character(),
    tier = character(), path = character())
  contract <- file.path(run_dir, "expected_artifacts.tsv")
  if (!file.exists(contract)) return(result)
  expected <- utils::read.delim(contract, quote = "", comment.char = "",
    check.names = FALSE, colClasses = "character", na.strings = NULL)
  expected <- expected[expected$stage %in% "single_de_gene_contacts" &
    expected$expectation %in% "required", , drop = FALSE]
  for (i in seq_len(nrow(expected))) {
    row <- expected[i, ]
    witnesses <- strsplit(row$witnesses, "|", fixed = TRUE)[[1L]]
    index <- grep("^file:.*[/]gene_contacts[/][^/]+[/]index[.]html$", witnesses, value = TRUE)
    if (length(index) != 1L)
      stop("LISA-CONTACT-050 invalid Gene contacts product contract.", call. = FALSE)
    path <- dirname(sub("^file:", "", index))
    tier <- basename(path)
    if (!identical(path, lisa_gene_contacts_path(row$analysis_id, row$collection, tier)))
      stop("LISA-CONTACT-050 Gene contacts product does not match its unit.", call. = FALSE)
    result[nrow(result) + 1L, ] <- list(row$analysis_id, row$collection, tier, path)
  }
  if (anyDuplicated(result[c("analysis_id", "collection")]))
    stop("LISA-CONTACT-050 more than one Gene contacts product for a single-DE unit.", call. = FALSE)
  lisa_gene_evidence_sort(result, c("analysis_id", "collection", "tier"))
}

# Render in the owning process after the worker pool is joined. Building in
# short scratch paths keeps Cairo away from forked children and preserves the
# standalone writer's rule against modifying a saved input run.
lisa_run_gene_contacts_unit <- function(run_dir, analysis_id, collection, tier,
    params, gene_evidence = FALSE) {
  managed_root <- getOption("lisaR.run_root", NULL)
  if (is.null(managed_root) ||
      !identical(lisa_path_key(run_dir), lisa_path_key(managed_root)) ||
      file.exists(file.path(run_dir, "run_manifest.tsv"))) {
    stop("LISA-CONTACT-020 pipeline contacts require an unpublished managed run.", call. = FALSE)
  }
  relative <- lisa_gene_contacts_path(analysis_id, collection, tier)
  out <- file.path(run_dir, relative)
  scratch <- tempfile("gc-")
  if (!dir.create(scratch, mode = "0700")) stop("Cannot create Gene contacts staging directory.", call. = FALSE)
  on.exit(lisa_guarded_delete(scratch, recursive = TRUE, run_root = NULL), add = TRUE)
  tables <- file.path(scratch, "t")
  figures <- file.path(scratch, "f")
  viewer <- file.path(scratch, "v")
  inputs <- lisa_gene_contacts_read_unit(run_dir, analysis_id, collection, tier)
  result <- lisa_gene_contacts_compute(inputs, do.call(lisa_gene_contacts_params, params))
  lisa_gene_contacts_write(result, tables)
  rm(result, inputs)
  lisa_gene_contacts_figures(tables, figures)
  back <- if (isTRUE(gene_evidence))
    lisa_presentation_relative(file.path(run_dir, "report_pages", "gene_evidence", "index.html"), out)
  evidence <- file.path(run_dir, "report_pages", "evidence", analysis_id, collection, "index.html")
  card <- if (file.exists(evidence)) lisa_presentation_relative(evidence, out)
  product <- lisa_gene_contacts_render_viewer(tables, viewer, figures,
    gene_evidence = back, category_evidence = card)

  required <- lisa_gene_contacts_required_files(viewer)
  if (!setequal(required, product$files))
    stop("LISA-CONTACT-050 unexpected Gene contacts file inventory: ",
      paste(c(setdiff(required, product$files), setdiff(product$files, required)), collapse = ", "),
      call. = FALSE)
  lisa_assert_report_paths(file.path(relative, product$files))
  lisa_assert_portable_path(file.path(out, product$files))
  # Publish the HTML last: a partially copied product is never advertised.
  for (path in c(setdiff(product$files, "index.html"), "index.html"))
    lisa_guarded_copy(file.path(viewer, path), file.path(out, path), run_root = run_dir)
  lisa_gene_contacts_attach_cards(out, evidence)
  file.path(relative, "index.html")
}

lisa_verify_gene_contacts <- function(run_dir) {
  tryCatch({
    catalogue <- lisa_gene_contacts_catalog(run_dir)
    root <- file.path(run_dir, "outputs", "single_de")
    analyses <- list.dirs(root, full.names = TRUE, recursive = FALSE)
    collections <- unlist(lapply(analyses, list.dirs, full.names = TRUE,
      recursive = FALSE), use.names = FALSE)
    collections <- as.character(collections)
    collections <- collections[startsWith(basename(collections), "collection_")]
    roots <- file.path(collections, "gene_contacts")
    roots <- roots[dir.exists(roots)]
    expected_roots <- file.path(run_dir, dirname(catalogue$path))
    findings <- paste0("gene_contacts_unexpected:", setdiff(roots, expected_roots), recycle0 = TRUE)
    for (path in catalogue$path) {
      expected <- file.path(path, lisa_gene_contacts_required_files(file.path(run_dir, path)))
      actual <- file.path(dirname(path), list.files(file.path(run_dir, dirname(path)),
        recursive = TRUE, all.files = TRUE, no.. = TRUE))
      bytes <- file.info(file.path(run_dir, expected))$size
      if (!setequal(expected, actual) || anyNA(bytes) || any(bytes == 0))
        findings <- c(findings, paste0("gene_contacts_inventory_mismatch:", path))
    }
    findings
  }, error = function(error) paste0("gene_contacts_contract_invalid:", conditionMessage(error)))
}
