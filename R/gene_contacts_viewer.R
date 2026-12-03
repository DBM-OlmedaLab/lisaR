# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Pack saved contact tables for the standalone viewer
#'
#' IDs are zero-based indices into sorted dictionaries. Tables use column
#' arrays, with one block per NES direction. Witness lists are shared across
#' cells: a category's support for a gene is the same in every cell of a view.
#' @noRd
lisa_gene_contacts_payload <- function(tables_dir) {
  prototypes <- lisa_gene_contacts_tables()
  read <- function(name, fields = names(prototypes[[name]])) {
    path <- lisa_contact_tsv_path(file.path(tables_dir, paste0(name, ".tsv")))
    # Select by header rather than position; skip the unused pair metrics.
    actual <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
    requested <- fields
    fields <- setdiff(fields, setdiff(lisa_contact_optional_columns(name), actual))
    if (name == "cells" && !"between_share" %in% actual) {
      fields <- requested <- setdiff(fields, "between_share")
    }
    if (anyDuplicated(actual) || !all(fields %in% actual))
      stop("LISA-CONTACT-040 unexpected columns in ", basename(path), ".", call. = FALSE)
    types <- rep("NULL", length(actual))
    types[match(fields, actual)] <- vapply(prototypes[[name]][fields], class, character(1L))
    x <- utils::read.delim(path, quote = "", comment.char = "", check.names = FALSE,
      colClasses = types, na.strings = NULL, fileEncoding = "UTF-8")
    # Writer uses NA for missing strings; keep literal gene/set IDs intact.
    for (field in intersect(names(x), c("supercategory_id", "supercategory_name")))
      x[[field]][x[[field]] %in% c("", "NA")] <- NA_character_
    x <- lisa_contact_restore_columns(x, name, prototypes[[name]])
    x[requested]
  }
  meta <- lisa_gene_evidence_sort(read("meta"), "key")
  if (!identical(meta$value[meta$key == "schema_version"], "1"))
    stop("LISA-CONTACT-040 unsupported contact table schema.", call. = FALSE)
  raw <- list(sets = read("sets", c("set_id", "set_name", "direction", "nes", "padj", "le_n")),
    assign = read("assign"), leading = read("leading_edges"),
    genes = read("genes", setdiff(names(prototypes$genes), "categories")),
    cells = read("cells"), shared = read("cell_genes"), order = read("order"),
    witness = read("witness"), modules = read("modules"),
    labels = read("module_labels"), layout = read("layout"), scopes = read("scopes",
      c("scope_type", "scope_id", "direction", "n_measurable")),
    core = read("core", c(names(prototypes$core)[1:8], "is_core")),
    edges = read("pairs", c(names(prototypes$pairs)[1:5], "jaccard", "edge")))
  matrix_tables <- lisa_contact_restore_matrix(list(cells = raw$cells, order = raw$order, meta = meta))
  raw[c("cells", "order")] <- matrix_tables[c("cells", "order")]
  pairs <- raw$edges
  raw$edges <- pairs[which(pairs$edge), setdiff(names(pairs), "edge"), drop = FALSE]
  rm(pairs)

  columns <- function(x) lapply(x, I)
  catalog <- function(table, type) {
    id <- paste0(type, "_id")
    x <- unique(table[!is.na(table[[id]]), c(id, paste0(type, "_name")), drop = FALSE])
    lisa_gene_evidence_sort(x, names(x))
  }
  categories <- catalog(raw$assign, "category")
  parents <- catalog(raw$assign, "supercategory")
  symbols <- lisa_gene_contacts_ids(raw$genes$gene)
  set_ids <- lisa_gene_contacts_ids(raw$leading$set_id)
  module_ids <- lisa_gene_contacts_ids(raw$modules$module_id)
  category_ids <- categories$category_id
  parent_ids <- parents$supercategory_id
  assign <- raw$assign[raw$assign$set_id %in% set_ids, ]
  links <- unique(raw$assign[c("category_id", "supercategory_id")])
  categories$parent <- match(links$supercategory_id[match(category_ids, links$category_id)], parent_ids) - 1L
  encode <- function(x) {
    for (field in intersect(names(x), c("gene", "set_id", "set_a", "set_b", "medoid_set_id",
        "category_id", "category_a", "category_b", "module_id"))) {
      dictionary <- switch(field, gene = symbols, module_id = module_ids,
        category_id = category_ids, category_a = category_ids, category_b = category_ids, set_ids)
      x[[field]] <- match(x[[field]], dictionary) - 1L
    }
    if ("scope_id" %in% names(x)) {
      x$scope_id <- ifelse(x$scope_type == "category",
        match(x$scope_id, category_ids), match(x$scope_id, parent_ids)) - 1L
      x$scope_type <- match(x$scope_type, c("category", "supercategory")) - 1L
    }
    if ("view" %in% names(x)) x$view <- match(x$view, c("all", "core")) - 1L
    x
  }

  blocks <- lapply(c("positive", "negative"), function(direction) {
    tables <- lapply(raw[setdiff(names(raw), "assign")], function(x) {
      encode(x[which(x$direction == direction), setdiff(names(x), "direction"), drop = FALSE])
    })
    tables$sets <- tables$sets[tables$sets$set_id %in% tables$leading$set_id, ]
    tables$sets <- cbind(tables$sets, lisa_contact_set_display(set_ids[tables$sets$set_id + 1L],
      tables$sets$set_name, meta$value[match("collection", meta$key)]))
    # Gene panel needs core membership, but not the non-core denominators.
    tables$core <- tables$core[which(tables$core$is_core), setdiff(names(tables$core), "is_core")]
    # Layout and edges are used only within a multi-set module.
    member <- tables$modules[which(tables$modules$module_size > 1L), ]
    scoped_set <- function(x, set) paste(x$scope_type, x$scope_id, x[[set]], sep = ":")
    module <- stats::setNames(member$module_id, scoped_set(member, "set_id"))
    a <- unname(module[scoped_set(tables$edges, "set_a")])
    b <- unname(module[scoped_set(tables$edges, "set_b")])
    tables$edges <- tables$edges[which(a == b), , drop = FALSE]
    layout <- tables$layout[scoped_set(tables$layout, "set_id") %in% names(module), , drop = FALSE]
    layout$le_n <- tables$sets$le_n[match(layout$set_id, tables$sets$set_id)]
    groups <- split(seq_len(nrow(layout)), paste(layout$scope_type, layout$scope_id, layout$module_id))
    displayed <- c("node_number", "draw_x", "draw_y", "badge_x", "badge_y")
    layout[displayed] <- list(integer(nrow(layout)), numeric(nrow(layout)), numeric(nrow(layout)),
      numeric(nrow(layout)), numeric(nrow(layout)))
    for (rows in groups) layout[rows, displayed] <- lisa_contact_numbered_layout(layout[rows, ])[displayed]
    geometry <- displayed[-1L]
    layout[geometry] <- lapply(layout[geometry], round, digits = 5L)
    tables$layout <- layout[setdiff(names(layout), c("le_n", "x", "y"))]

    tables$cells <- lisa_gene_evidence_sort(tables$cells, c("view", "category_a", "category_b"))
    cell_key <- function(x) paste(x$view, x$category_a, x$category_b, sep = ":")
    keys <- cell_key(tables$cells)
    shared <- tables$shared
    shared$cell <- match(cell_key(shared), keys) - 1L
    witness <- tables$witness
    witness$cell <- match(cell_key(witness), keys) - 1L
    side_key <- function(view, category, gene) paste(view, category, gene, sep = ":")
    left <- side_key(shared$view, shared$category_a, shared$gene)
    right <- side_key(shared$view, shared$category_b, shared$gene)
    support <- data.frame(key = side_key(witness$view,
      ifelse(witness$side == "a", witness$category_a, witness$category_b), witness$gene),
      set_id = witness$set_id)
    by_side <- split(support$set_id, support$key)
    by_side <- by_side[sort(names(by_side), method = "radix")]
    lists <- lapply(by_side, function(x) I(sort(unique(x), method = "radix")))
    shared$left <- match(left, names(lists)) - 1L
    shared$right <- match(right, names(lists)) - 1L
    # Confirm that the factored representation is lossless, even if a
    # future table producer writes cell-specific support instead.
    if (nrow(witness) != sum(lengths(lists)[c(shared$left, shared$right) + 1L]) ||
        anyDuplicated(witness[c("cell", "gene", "side", "set_id")]) ||
        !all(paste(witness$cell, witness$gene) %in% paste(shared$cell, shared$gene)) ||
        any(!witness$side %in% c("a", "b")))
      stop("LISA-CONTACT-041 inconsistent witness rows.", call. = FALSE)
    shared$between <- shared$class == "between_sets"
    tables$shared <- shared[c("cell", "gene", "between", "has_identical_set_witness", "left", "right")]
    tables$witness <- NULL
    packed <- lapply(tables, function(x) columns(lisa_gene_evidence_sort(x, names(x))))
    packed$witness <- unname(lists)
    packed
  })
  names(blocks) <- c("positive", "negative")
  settings <- stats::setNames(meta$value, meta$key)
  list(schema_version = 1L, meta = as.list(settings),
    network_note = lisa_contact_network_note(settings), extended_note = lisa_contact_extended_note,
    symbols = I(symbols), set_ids = I(set_ids), module_ids = I(module_ids),
    categories = columns(categories), parents = columns(parents),
    assign = columns(lisa_gene_evidence_sort(encode(assign[c("set_id", "category_id")]),
      c("set_id", "category_id"))), directions = blocks)
}

#' Render a self-contained directory for the offline gene-contact viewer
#'
#' The full downloads and optional static figures are staged beside the
#' viewer, so a directory move or ZIP export does not break any links.
#' @noRd
lisa_gene_contacts_render_viewer <- function(tables_dir, out_dir, figures_dir = NULL,
    gene_evidence = NULL, category_evidence = NULL) {
  # Contact tables hold run-relative provenance, not the original absolute
  # source path. Check for actual managed run roots (including unpublished
  # staging), not a destination lock beside an unrelated scratch directory.
  parent <- lisa_path_canonical(out_dir)
  repeat {
    if (any(file.exists(file.path(parent, c("run_manifest.tsv", "run_contract.tsv")))))
      stop("LISA-CONTACT-020 out_dir must be outside the source run.", call. = FALSE)
    if (identical(parent, dirname(parent))) break
    parent <- dirname(parent)
  }
  if (!is.null(lisa_path_relative_within(out_dir, tables_dir)) ||
      (!is.null(figures_dir) && !is.null(lisa_path_relative_within(out_dir, figures_dir))))
    stop("LISA-CONTACT-042 out_dir must be separate from the input directories.", call. = FALSE)

  root <- system.file("gene-contacts", package = "lisaR")
  if (!nzchar(root)) stop("Installed gene-contact viewer assets are missing.", call. = FALSE)
  shell <- system.file("report_assets", package = "lisaR")
  assets <- c("assets/viewer.css", "assets/viewer.js",
    "assets/lisa_shell.css", "assets/lisa_pastel.css", "assets/lisa-mark.svg")
  asset_files <- c(file.path(root, c("viewer.css", "viewer.js")),
    file.path(shell, c("lisa_shell.css", "lisa_pastel.css", "LISA_logo_C_compact_icon_muted_red_S.svg")))
  data_paths <- file.path("assets", c("data.js", "modules.js"))
  table_names <- names(lisa_gene_contacts_tables())
  tsv <- basename(lisa_contact_tsv_path(file.path(tables_dir, paste0(table_names, ".tsv"))))
  tsv <- tsv[file.exists(file.path(tables_dir, tsv))]
  fig <- if (is.null(figures_dir)) character() else list.files(figures_dir,
    pattern = "^(gene_(recurrence|specificity)|category_contacts|modules_(category|supercategory))_(pos|neg)[A-Za-z0-9_+-]*[.](png|pdf|tsv([.]gz)?)$")
  if (!is.null(figures_dir) && file.exists(file.path(figures_dir, "index.tsv"))) fig <- c(fig, "index.tsv")
  fig <- sort(fig, method = "radix")
  table_paths <- paste0("tables/", tsv, recycle0 = TRUE)
  figure_paths <- paste0("figures/", fig, recycle0 = TRUE)
  paths <- c(assets, table_paths, figure_paths)
  lisa_assert_report_paths(c("index.html", paths, data_paths))

  payload <- lisa_gene_contacts_payload(tables_dir)
  out_dir <- lisa_run_root(out_dir)
  json <- function(x) gsub("<", "\\u003c", jsonlite::toJSON(x, auto_unbox = TRUE,
    na = "null", null = "null", digits = 17), fixed = TRUE)
  if (!is.null(gene_evidence)) payload$gene_evidence <- gene_evidence
  if (!is.null(category_evidence)) payload$category_evidence <- category_evidence
  # The same compact tables serve both pages. Only cards load network geometry,
  # and only the collection viewer loads the cell/witness data.
  directions <- payload$directions
  payload$directions <- NULL
  select <- function(fields) lapply(directions, function(block) block[fields])
  shared <- select(c("sets", "genes", "leading", "modules", "core", "scopes"))
  geometry <- select(c("labels", "layout", "edges"))
  blocks <- lapply(select(c("cells", "shared", "witness", "order")), json)
  # Encode blocks as strings so only the selected direction is parsed on opening.
  script <- function(name, data, path) {
    lisa_guarded_write(file.path(out_dir, path), function(target) {
      writeLines(enc2utf8(paste0("window.", name, " = ", json(data), ";")), target, useBytes = TRUE)
    }, run_root = out_dir)
  }
  script("lisaContactData", list(catalog = payload, directions = lapply(shared, json)), data_paths[[1L]])
  script("lisaContactGeometry", lapply(geometry, json), data_paths[[2L]])
  html <- readLines(file.path(root, "viewer.html"), warn = FALSE, encoding = "UTF-8")
  hrefs <- function(paths) vapply(paths, function(path) {
    url <- paste0(dirname(path), "/", utils::URLencode(basename(path), reserved = TRUE))
    sprintf('<a href="%s">%s</a>', url, basename(path))
  }, character(1L), USE.NAMES = FALSE)
  params <- c("gsea_padj_cutoff", "categories", "similarity", "min_similarity", "linkage",
    "cut_height", "core_fraction", "min_intersection", "core_singletons", "seed")
  label <- c("GSEA adjusted P cutoff", "Category selection", "Set similarity", "Edge threshold",
    "Linkage", "Cut height", "Core fraction", "Minimum shared genes", "Singletons in core contacts", "Seed")
  escape <- function(x) {
    for (pair in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;")))
      x <- gsub(pair[[1L]], pair[[2L]], x, fixed = TRUE)
    x
  }
  entries <- vapply(params, function(name) {
    value <- payload$meta[[name]]
    if (is.null(value) || is.na(value)) "Not recorded" else value
  }, character(1L))
  replacements <- list(
    SCOPE = escape(paste(stats::na.omit(unlist(payload$meta[c("analysis_id", "collection", "tier")])),
      collapse = " \u00b7 ")),
    PARAMETERS = paste(sprintf("<div><dt>%s</dt><dd>%s</dd></div>", label, escape(entries)), collapse = "\n"),
    TABLES = paste(hrefs(table_paths), collapse = "\n"),
    FIGURES = if (length(fig)) paste(hrefs(figure_paths), collapse = "\n") else "No static figures supplied.",
    DATA = unlist(Map(function(name, data) sprintf(
      '<script type="application/json" id="contact-%s">%s</script>', name, data),
      names(blocks), blocks), use.names = FALSE))
  for (name in names(replacements)) {
    placeholder <- which(html == paste0("<!-- ", name, " -->"))
    if (length(placeholder) != 1L) stop("Invalid contact viewer template.", call. = FALSE)
    html[[placeholder]] <- paste(replacements[[name]], collapse = "\n")
  }
  source <- c(asset_files, file.path(tables_dir, tsv)[seq_along(tsv)],
    file.path(figures_dir, fig)[seq_along(fig)])
  for (i in seq_along(paths)) {
    dest <- file.path(out_dir, paths[[i]])
    if (identical(normalizePath(source[[i]], winslash = "/", mustWork = TRUE), dest)) next
    lisa_guarded_write(dest, function(target) {
      if (!file.copy(source[[i]], target, overwrite = TRUE))
        stop("Cannot copy contact viewer file: ", source[[i]], call. = FALSE)
    }, run_root = out_dir)
  }
  index <- file.path(out_dir, "index.html")
  lisa_guarded_write(index, function(target) writeLines(enc2utf8(html), target, useBytes = TRUE),
    run_root = out_dir)
  invisible(list(html = index, files = c("index.html", paths, data_paths),
    payload_bytes = c(stats::setNames(file.info(file.path(out_dir, data_paths))$size, basename(data_paths)),
      vapply(blocks, function(x) nchar(enc2utf8(x), type = "bytes"), integer(1L)))))
}
lisa_gene_contacts_attach_cards <- function(path, evidence_index) {
  assets <- file.path(path, "assets", c("viewer.css", "data.js", "modules.js", "viewer.js"))
  if (!file.exists(evidence_index) || !all(file.exists(assets))) return(invisible(FALSE))
  relative <- function(file) lisa_navigation_escape(lisa_presentation_relative(file, dirname(evidence_index)))
  links <- vapply(assets, relative, character(1L))
  viewer <- relative(file.path(path, "index.html"))
  html <- paste(readLines(evidence_index, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  # Replace the same marked blocks when rerendering an already assembled page.
  html <- gsub("<!-- contact-(style|scripts)-start -->.*?<!-- contact-(style|scripts)-end -->",
    "", html, perl = TRUE)
  css <- paste0('<!-- contact-style-start --><link rel="stylesheet" href="', links[[1L]],
    '"><!-- contact-style-end -->')
  scripts <- paste0('<!-- contact-scripts-start -->',
    paste0('<script src="', links[2:3], '"></script>', collapse = ""),
    '<script src="', links[[4L]], '" data-collection-viewer="', viewer, '"></script>',
    '<!-- contact-scripts-end -->')
  html <- sub("</head>", paste0(css, "</head>"), html, fixed = TRUE)
  marker <- '<script src="assets/category-evidence.js"'
  if (!grepl(marker, html, fixed = TRUE))
    stop("LISA-CONTACT-051 category evidence script marker missing.", call. = FALSE)
  html <- sub(marker, paste0(scripts, marker), html, fixed = TRUE)
  lisa_guarded_write(evidence_index, function(target) writeLines(html, target, useBytes = TRUE))
  invisible(TRUE)
}
