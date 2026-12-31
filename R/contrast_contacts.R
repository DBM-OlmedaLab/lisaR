# Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3.

#' Project A and B contact tables onto shared category coordinates
#' @noRd
lisa_contrast_contact_summary <- function(a, b, category_ids, top_genes = 40L) {
  sides <- list(A = a, B = b)
  directions <- c("positive", "negative")
  by_direction <- lapply(directions, function(direction) {
    catalogs <- lapply(sides, lisa_contact_figure_categories, direction = direction)
    catalogs <- do.call(rbind, catalogs)
    # Use one common order. Keep the endpoint dictionary grouping even
    # when only one endpoint covers a category; ID breaks ties.
    catalogs <- lisa_gene_evidence_sort(catalogs, c("supercategory_id", "category_id"))
    groups <- catalogs[!duplicated(catalogs$category_id) & catalogs$category_id %in% category_ids, ]
    ids <- groups$category_id
    matrix <- expand.grid(column = ids, row = ids, stringsAsFactors = FALSE)
    matrix <- cbind(data.frame(direction = rep(direction, nrow(matrix))), matrix)
    matrix$row_position <- match(matrix$row, ids)
    matrix$column_position <- match(matrix$column, ids)
    matrix$side <- c("B", "diagonal", "A")[sign(matrix$column_position - matrix$row_position) + 2L]
    matrix$row_name <- groups$category_name[matrix$row_position]
    matrix$column_name <- groups$category_name[matrix$column_position]
    matrix$between_share <- rep(NA_real_, nrow(matrix))
    matrix$n_between_sets <- rep(NA_integer_, nrow(matrix))
    matrix$status <- ifelse(matrix$side == "diagonal", "diagonal", "not_evaluable")
    matrix$na_reason <- rep("", nrow(matrix))
    for (side in names(sides)) {
      cells <- sides[[side]]$cells
      cells <- cells[cells$view == "all" & cells$direction == direction, ]
      rows <- which(matrix$side == side)
      idx <- match(paste(matrix$row[rows], matrix$column[rows], sep = "\r"),
        c(paste(cells$category_a, cells$category_b, sep = "\r"),
          paste(cells$category_b, cells$category_a, sep = "\r")))
      found <- which(!is.na(idx))
      at <- rows[found]
      original <- ((idx[found] - 1L) %% nrow(cells)) + 1L
      matrix[at, c("between_share", "n_between_sets", "status", "na_reason")] <-
        cells[original, c("between_share", "n_between_sets", "status", "na_reason")]
      reversed <- at[idx[found] > nrow(cells)]
      # The saved reasons refer to the canonical pair's A/B category
      # positions. In this source a: and b: mean displayed row and column.
      # A reason can record both positions separated by a semicolon.
      matrix$na_reason[reversed] <- gsub("~:", "b:", gsub("b:", "a:",
        gsub("a:", "~:", matrix$na_reason[reversed], fixed = TRUE), fixed = TRUE), fixed = TRUE)
      matrix$na_reason[rows[is.na(idx)]] <- "category_pair_not_in_endpoint_matrix"
    }
    matrix$scale_max <- rep(ceiling(max(c(0, matrix$between_share), na.rm = TRUE) * 100) / 100,
      nrow(matrix))

    ag <- a$genes[a$genes$direction == direction, ]
    bg <- b$genes[b$genes$direction == direction, ]
    genes <- lisa_gene_contacts_ids(c(ag$gene, bg$gene))
    ia <- match(genes, ag$gene); ib <- match(genes, bg$gene)
    acore <- genes %in% a$core$gene[which(a$core$direction == direction & a$core$is_core)]
    bcore <- genes %in% b$core$gene[which(b$core$direction == direction & b$core$is_core)]
    gene_table <- cbind(data.frame(direction = rep(direction, length(genes)), gene = genes,
      n_sets_a = ag$n_sets_le[ia], n_sets_b = bg$n_sets_le[ib],
      class = c("leading edge only", "core in A only", "core in B only", "core in both")[
        1L + acore + 2L * bcore]), lisa_contrast_gene_values(genes, a, b))
    get_incidence <- function(unit) {
      le <- unit$leading_edges[unit$leading_edges$direction == direction, c("gene", "set_id")]
      unique(merge(le, unit$assign[unit$assign$category_id %in% category_ids, c("set_id", "category_id")],
        by = "set_id", sort = FALSE))
    }
    inc <- lapply(sides, get_incidence)
    locations <- unique(do.call(rbind, inc)[c("gene", "category_id")])
    grouped <- split(locations$category_id, locations$gene)
    gene_table$categories <- vapply(genes, function(gene)
      paste(lisa_gene_contacts_ids(as.character(grouped[[gene]])), collapse = ";"), character(1L))
    # As in the single-unit figure, rank by distinct-set category contacts,
    # category coverage, then DE evidence. Count each pair only once.
    contacts <- unique(do.call(rbind, lapply(sides, function(unit) {
      x <- unit$cell_genes
      x[which(x$view == "all" & x$direction == direction & x$class == "between_sets"),
        c("category_a", "category_b", "gene")]
    })))
    contacts <- contacts[contacts$category_a %in% ids & contacts$category_b %in% ids, ]
    ranked_locations <- locations[locations$category_id %in% ids, ]
    rank <- data.frame(gene = genes,
      n_cells_between = tabulate(match(contacts$gene, genes), length(genes)),
      n_categories = tabulate(match(ranked_locations$gene, genes), length(genes)),
      lisa_contrast_de_keys(gene_table))
    top <- utils::head(lisa_gene_contacts_rank_genes(rank[rank$n_categories > 0L, ],
      padj_available = lisa_contrast_padj_available(a, b)), top_genes)
    recurrence <- expand.grid(gene = top$gene, side = names(sides), category_id = ids, stringsAsFactors = FALSE)
    recurrence <- cbind(data.frame(direction = rep(direction, nrow(recurrence))), recurrence)
    recurrence$category_name <- groups$category_name[match(recurrence$category_id, ids)]
    recurrence$gene_position <- match(recurrence$gene, top$gene)
    recurrence$category_position <- match(recurrence$category_id, ids)
    recurrence$n_sets_with_gene <- rep(NA_integer_, nrow(recurrence))
    recurrence$na_reason <- rep("", nrow(recurrence))
    nr <- nrow(top)
    for (side in names(sides)) {
      scope <- sides[[side]]$scopes
      measured <- scope$scope_id[which(scope$direction == direction & scope$scope_type == "category" &
        scope$n_measurable > 0)]
      obs <- inc[[side]]
      index <- (match(obs$category_id, ids) - 1L) * nr + match(obs$gene, top$gene)
      count <- tabulate(index, nr * length(ids))
      at <- which(recurrence$side == side)
      available <- recurrence$category_id[at] %in% measured
      recurrence$n_sets_with_gene[at[available]] <- count[available]
      recurrence$na_reason[at[!available]] <- "no_measurable_sets"
      column <- paste0("n_sets_", tolower(side))
      gene_table[[column]][is.na(gene_table[[column]])] <- 0L
    }
    list(matrix = matrix, recurrence = recurrence, genes = gene_table)
  })
  combined <- stats::setNames(lapply(names(by_direction[[1L]]), function(name) {
    do.call(rbind, lapply(by_direction, `[[`, name))
  }), names(by_direction[[1L]]))
  combined$genes <- lisa_contrast_merge_gene_directions(combined$genes, lisa_contrast_padj_available(a, b))
  combined
}

#' Collapse positive and negative leading-edge memberships for the gene table
#' @noRd
lisa_contrast_merge_gene_directions <- function(table, padj_available = NULL) {
  table$direction <- NULL
  if (!nrow(table)) return(table)
  gene <- lisa_gene_contacts_ids(table$gene)
  rows <- split(seq_len(nrow(table)), table$gene)[gene]
  out <- table[match(gene, table$gene), ]
  sum_sets <- function(name) vapply(rows, function(i) sum(table[[name]][i]), integer(1L))
  out$n_sets_a <- sum_sets("n_sets_a")
  out$n_sets_b <- sum_sets("n_sets_b")
  core <- function(side) vapply(rows, function(i)
    any(table$class[i] %in% c("core in both", paste("core in", side, "only"))), logical(1L))
  out$class <- c("leading edge only", "core in A only", "core in B only", "core in both")[
    1L + core("A") + 2L * core("B")]
  out$categories <- vapply(rows, function(i) paste(lisa_gene_contacts_ids(
    unlist(strsplit(table$categories[i], ";", fixed = TRUE))), collapse = ";"), character(1L))
  out <- out[lisa_contrast_contact_gene_order(out, padj_available), ]
  rownames(out) <- NULL
  out
}

lisa_contrast_padj_available <- function(a, b) {
  any(vapply(list(a, b), function(unit) {
    if (!is.null(unit$statistics)) return(any(is.finite(unit$statistics$padj %||% numeric())))
    any(is.finite(unit$genes$padj %||% numeric()))
  }, logical(1)))
}

lisa_contrast_de_keys <- function(table) {
  get <- function(name) lisa_contact_de_column(table, name)
  data.frame(padj = pmin(get("padj_a"), get("padj_b"), na.rm = TRUE),
    log2FC = pmax(abs(get("log2FC_a")), abs(get("log2FC_b")), na.rm = TRUE),
    gene_stat = pmax(abs(get("statistic_a")), abs(get("statistic_b")), na.rm = TRUE))
}

lisa_contrast_contact_gene_order <- function(table, padj_available = NULL) {
  class <- match(table$sign_class,
    c("same sign", "opposite sign", "A only", "B only", "zero on one side", "unavailable"))
  lisa_contact_de_order(cbind(table["gene"], lisa_contrast_de_keys(table)), class,
    padj_available = padj_available)
}

#' Attach the contrast projection to an existing offline evidence page
#'
#' Both saved endpoint tables must be present before publishing contact files.
#' @noRd
lisa_render_contrast_contacts <- function(run_dir, evidence, output_dir, expected_direction = NULL) {
  m <- evidence$metadata
  sides <- c(A = m$analysis_a, B = m$analysis_b)
  paths <- vapply(sides, function(id) file.path(run_dir,
    lisa_gene_contacts_path(id, m$collection, m$tier)), character(1L))
  prototypes <- lisa_gene_contacts_tables()
  fields <- c("meta", "sets", "assign", "core", "genes",
    "leading_edges", "scopes", "cells", "cell_genes", "order")
  tables <- lapply(paths, function(path)
    stats::setNames(lisa_contact_tsv_path(file.path(path, "tables", paste0(fields, ".tsv"))), fields))
  if (!all(file.exists(unlist(tables)))) return(invisible(FALSE))
  read_unit <- function(path, id, files) {
    tabs <- stats::setNames(lapply(fields, function(name) {
      file <- files[[name]]
      proto <- prototypes[[name]]
      header <- strsplit(readLines(file, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
      required <- setdiff(names(proto), c(lisa_contact_optional_columns(name),
        if (name == "cells") "between_share"))
      if (anyDuplicated(header) || !all(required %in% header))
        stop("LISA-CONTACT-040 unexpected columns in ", basename(file), ".", call. = FALSE)
      tab <- utils::read.delim(file, quote = "", comment.char = "", check.names = FALSE,
        fileEncoding = "UTF-8", colClasses = vapply(proto[intersect(names(proto), header)], class, character(1L)),
        na.strings = if ("gene" %in% names(proto)) NULL else "NA")
      lisa_contact_restore_columns(lisa_restore_run_ids(tab), name, proto)
    }), fields)
    # The contact index covers only leading-edge genes. The saved DE table
    # can also supply a measured statistic on the side with no LE membership.
    parent <- dirname(dirname(path))
    de <- file.path(parent, "inputs", paste0(id, "_standardized_DE.tsv"))
    mapping <- file.path(parent, "qc", paste0(id, "_input_column_mapping.tsv"))
    if (file.exists(de)) {
      de <- lisa_evidence_read(de)
      mapping <- if (file.exists(mapping)) lisa_evidence_read(mapping) else NULL
      tabs$statistics <- lisa_gene_contacts_saved_statistics(de, mapping, NULL, id)
    }
    lisa_contact_restore_matrix(tabs)
  }
  units <- Map(read_unit, paths, sides, tables)
  expected <- list(analysis_id = unname(sides), collection = rep(m$collection, 2L),
    tier = rep(m$tier, 2L), schema_version = rep("1", 2L))
  for (key in names(expected)) {
    values <- lapply(units, function(x) x$meta$value[which(x$meta$key == key)])
    if (!identical(unname(values), as.list(expected[[key]])))
      stop("LISA-CONTACT-052 contrast contact endpoint does not match ", key, ".", call. = FALSE)
  }
  category_ids <- evidence$categories$category_id
  summary <- lisa_contrast_contact_summary(units$A, units$B, category_ids)
  catalog <- unique(evidence$categories[c("category_id", "category_display_name", "macrogroup_id", "macrogroup_name")])
  info <- list(labels = list(A = m$analysis_label_a, B = m$analysis_label_b),
    expected_direction = lisa_contrast_expected_direction(expected_direction), categories = catalog)
  json <- function(x) gsub("<", "\\u003c", jsonlite::toJSON(x, auto_unbox = TRUE,
    dataframe = "rows", na = "null", null = "null", digits = 17), fixed = TRUE)
  template <- system.file("contrast-contacts", package = "lisaR")
  widget <- system.file("gene-contacts", package = "lisaR")
  table_paths <- file.path("contacts", paste0(names(summary), ".tsv"))
  files <- c("contacts.html", paste0(table_paths, ".gz"), "assets/contact-cards.js",
    "assets/contact-cards.css", "assets/contrast-contacts.js", "assets/contrast-contacts.css",
    "assets/contact-summary.js")
  lisa_assert_report_paths(file.path("report_pages", "contrast_evidence",
    basename(dirname(output_dir)), basename(output_dir), files))
  for (name in c("contrast-contacts.js", "contrast-contacts.css", "contact-summary.js"))
    lisa_guarded_copy(file.path(template, name), file.path(output_dir, "assets", name), overwrite = TRUE)
  for (ext in c("css", "js"))
    lisa_guarded_copy(file.path(widget, paste0("viewer.", ext)),
      file.path(output_dir, "assets", paste0("contact-cards.", ext)), overwrite = TRUE)
  for (i in seq_along(summary)) table_paths[[i]] <- file.path("contacts", basename(
    lisa_contact_write_tsv(file.path(output_dir, table_paths[[i]]), function(con)
      utils::write.table(lisa_tsv_safe_fields(summary[[i]]), con, sep = "\t",
        quote = FALSE, row.names = FALSE, na = ""))))
  params <- lisa_gene_contacts_params()
  # Both endpoints are normally written with the same run settings. Where
  # they differ, use the shared defaults only for the differing settings.
  for (key in names(params)) {
    values <- lapply(units, function(unit) unit$meta$value[unit$meta$key == key])
    if (length(values$A) == 1L && identical(values$A, values$B))
      params[[key]] <- switch(typeof(params[[key]]), double = as.numeric(values$A),
        integer = as.integer(values$A), logical = as.logical(values$A), values$A)
  }
  params <- do.call(lisa_gene_contacts_params, params)
  joint <- lisa_contrast_joint_inputs(evidence, units$A, units$B)
  assign <- unique(rbind(units$A$assign, units$B$assign))
  scopes <- list(category = split(as.character(evidence$sets$pathway), as.character(evidence$sets$category_id)),
    supercategory = split(as.character(evidence$sets$pathway),
      catalog$macrogroup_id[match(evidence$sets$category_id, catalog$category_id)]))
  scopes$supercategory <- scopes$supercategory[lisa_gene_contacts_ids(names(scopes$supercategory))]
  # Send each LE only once; the browser constructs the expanded incidence
  # when requested instead of serializing a dense matrix for every view.
  leading <- lapply(joint$leading, function(side) side[lengths(side) > 0L])
  cards <- lapply(names(scopes), function(type) {
    ids <- lisa_gene_contacts_ids(names(scopes[[type]]))
    stats::setNames(lapply(ids, function(id) {
      stats::setNames(lapply(c("all", "same", "opposite"), function(view)
        lisa_contrast_joint_scope(joint, type, id, view, scopes[[type]][[id]], assign, params)),
        c("all", "same", "opposite"))
    }), ids)
  })
  names(cards) <- names(scopes)
  figure_index <- lisa_contrast_joint_figures(cards, catalog, leading, params, output_dir, info$labels)
  page <- paste(readLines(file.path(template, "summary.html"), warn = FALSE), collapse = "\n")
  for (i in seq_along(summary))
    page <- sub(paste0("CONTACT_", toupper(names(summary)[[i]])), table_paths[[i]], page, fixed = TRUE)
  inject <- function(id, data) paste0('<script id="', id, '" type="application/json">', json(data), '</script>')
  page <- sub("<!-- SUMMARY_DATA -->", inject("contrast-contact-summary", c(info, summary)), page, fixed = TRUE)
  lisa_guarded_write(file.path(output_dir, "contacts.html"),
    function(path) writeLines(enc2utf8(page), path, useBytes = TRUE))
  index <- file.path(output_dir, "index.html")
  html <- paste(readLines(index, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  # Delimit the insertion for idempotent rebuilds and saved report staging.
  html <- gsub("<!-- contrast-contacts-(style|scripts)-start -->.*?<!-- contrast-contacts-\\1-end -->",
    "", html, perl = TRUE)
  css <- paste0('<!-- contrast-contacts-style-start --><link rel="stylesheet" href="assets/contact-cards.css">',
    '<link rel="stylesheet" href="assets/contrast-contacts.css"><!-- contrast-contacts-style-end -->')
  scripts <- paste0('<!-- contrast-contacts-scripts-start -->',
    inject("contrast-contacts-data", c(info, list(cards = cards, leading = leading,
      figure_sources = stats::setNames(as.list(figure_index$source), figure_index$figure),
      core_fraction = params$core_fraction, network_note = lisa_contact_network_note(unlist(params))))),
    '<script src="assets/contact-cards.js" data-help-only="true"></script>',
    '<script src="assets/contrast-contacts.js"></script><!-- contrast-contacts-scripts-end -->')
  html <- sub("</head>", paste0(css, "</head>"), html, fixed = TRUE)
  marker <- '<script src="assets/contrast-evidence.js"'
  if (!grepl(marker, html, fixed = TRUE)) stop("Contrast evidence script marker missing.", call. = FALSE)
  html <- sub(marker, paste0(scripts, marker), html, fixed = TRUE)
  lisa_guarded_write(index, function(path) writeLines(enc2utf8(html), path, useBytes = TRUE))
  invisible(TRUE)
}
