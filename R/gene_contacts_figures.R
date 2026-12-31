# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

# ggplot2 resolves the data pronoun inside each aesthetic mapping.
utils::globalVariables(".data")

#' Render static figures from saved leading-edge contact tables
#'
#' Each PDF contains all pages; module PNGs preview the first page.
#' The neighbouring source TSV contains the plotted data for all pages.
#' @noRd
lisa_gene_contacts_figures <- function(tables_dir, out_dir, top_genes = 40L,
    max_modules = 6L, top_core = 10L) {
  limits <- list(top_genes = top_genes, max_modules = max_modules, top_core = top_core)
  for (name in names(limits)) {
    n <- limits[[name]]
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
        n > .Machine$integer.max || n != floor(n))
      stop("LISA-CONTACT-030 ", name, " must be a positive integer.", call. = FALSE)
  }
  prototypes <- lisa_gene_contacts_tables()
  needed <- c("meta", "sets", "assign", "leading_edges", "pairs", "modules", "module_labels", "scopes",
    "layout", "core", "cells", "order", "genes")
  tables <- stats::setNames(lapply(needed, function(name) {
    path <- lisa_contact_tsv_path(file.path(tables_dir, paste0(name, ".tsv")))
    prototype <- prototypes[[name]]
    header <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1L]]
    types <- vapply(prototype[intersect(names(prototype), header)], class, character(1L))
    # Preserve literal symbols such as "NA" in the incidence, core and gene tables.
    na_values <- if ("gene" %in% names(prototype)) NULL else "NA"
    table <- utils::read.delim(path, quote = "", comment.char = "", check.names = FALSE,
      colClasses = types, na.strings = na_values)
    table <- lisa_contact_restore_columns(lisa_restore_run_ids(table), name, prototype)
    fields <- if (name == "cells") setdiff(names(prototype), "between_share") else names(prototype)
    lisa_require_columns(table, fields, paste("Contact table", name))
    table
  }), needed)
  tables <- lisa_contact_restore_matrix(tables)
  out_dir <- lisa_run_root(out_dir)
  result <- lapply(c("positive", "negative"), function(direction) {
    groups <- lisa_contact_figure_categories(tables, direction)
    status <- tables$meta$value[match("contacts_status", tables$meta$key)]
    no_categories <- if (identical(status, "not_evaluable"))
      "Category inference is unavailable." else "No categories met the selection criterion."
    suffix <- if (direction == "positive") "pos" else "neg"
    scopes <- tables$scopes[tables$scopes$scope_type == "category" &
      tables$scopes$direction == direction, ]
    groups$n_sets_measurable <- scopes$n_measurable[match(groups$category_id, scopes$scope_id)]
    measured <- !is.na(groups$n_sets_measurable) & groups$n_sets_measurable > 0L
    dropped <- groups$category_name[!measured]
    display <- groups[measured, , drop = FALSE]
    empty_reason <- if (length(dropped)) "No selected categories have measurable sets in this direction." else
      no_categories
    recurrence <- lisa_contact_recurrence_figure(tables, display, direction, top_genes, empty_reason, dropped)
    specificity <- lisa_contact_recurrence_figure(tables, display, direction, top_genes, empty_reason,
      dropped, gene_order = "specificity")
    contacts <- lisa_contact_matrix_figure(tables, display, direction, empty_reason, dropped)
    category <- lisa_contact_module_figures(tables, groups, direction, "category",
      max_modules, top_core, no_categories)
    supercategory <- lisa_contact_module_figures(tables, groups, direction, "supercategory",
      max_modules, top_core, no_categories)
    figures <- list(gene_recurrence = list(recurrence), gene_specificity = list(specificity),
      category_contacts = contacts,
      modules_category = category, modules_supercategory = supercategory)
    regular <- lapply(names(figures), function(name) {
      previews <- if (startsWith(name, "modules_")) 1L else
        seq_along(figures[[name]])
      lisa_contact_save_pages(figures[[name]], out_dir, paste(name, suffix, sep = "_"), previews)
    })
    extended <- lapply(c("category", "supercategory"), function(type) {
      stem <- paste("modules", type, suffix, "full", sep = "_")
      lisa_contact_save_full_modules(tables, groups, direction, type, out_dir, stem, no_categories)
    })
    do.call(rbind, c(regular, extended))
  })
  result <- do.call(rbind, result)
  index <- unique(rbind(
    data.frame(figure = basename(result$pdf), source = basename(result$source)),
    data.frame(figure = basename(result$png), source = basename(result$source))))
  index <- lisa_gene_evidence_sort(index[!is.na(index$figure), ], "figure")
  lisa_guarded_write(file.path(out_dir, "index.tsv"), function(path) {
    con <- file(path, open = "wt")
    on.exit(close(con))
    lisa_write_figure_source_tsv(index, con)
  }, run_root = out_dir)
  result
}

lisa_contact_wrap <- function(x, width) {
  vapply(x, function(label) paste(strwrap(label, width = width), collapse = "\n"),
    character(1L), USE.NAMES = FALSE)
}

lisa_contact_figure_categories <- function(tables, direction) {
  ord <- tables$order[tables$order$view == "all" &
    tables$order$direction == direction & tables$order$order_type == "supercategory", ]
  ids <- ord$category_id[order(ord$position, method = "radix")]
  columns <- c("category_id", "category_name", "supercategory_id", "supercategory_name")
  catalog <- unique(tables$assign[columns])
  catalog <- catalog[match(ids, catalog$category_id), , drop = FALSE]
  missing <- is.na(catalog$supercategory_id) | !nzchar(catalog$supercategory_id)
  catalog$supercategory_id[missing] <- ""
  catalog$supercategory_name[missing] <- "No supercategory"
  for (field in c("category", "supercategory")) {
    label <- paste0(field, "_name")
    absent <- is.na(catalog[[label]]) | !nzchar(catalog[[label]])
    catalog[[label]][absent] <- catalog[[paste0(field, "_id")]][absent]
  }
  duplicate <- duplicated(catalog$category_name) | duplicated(catalog$category_name, fromLast = TRUE)
  catalog$category_name[duplicate] <- paste0(catalog$category_name[duplicate],
    " (", catalog$category_id[duplicate], ")")
  catalog
}

lisa_contact_empty_page <- function(title, direction, reason, source, key = "", caption = "") {
  plot <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = lisa_contact_wrap(reason, 65),
      colour = "#465568", size = 4.2, lineheight = 1.1) +
    ggplot2::labs(title = title, subtitle = paste(tools::toTitleCase(direction), "enrichment"), caption = caption) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 16),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#465568"),
      plot.margin = ggplot2::margin(18, 20, 18, 20))
  list(plot = plot, source = source, reason = reason, key = key, width = 7.5, height = 2.6 + .15 * sum(strsplit(caption, "\n", fixed = TRUE)[[1L]] != ""))
}

lisa_contact_heat_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = .5),
      axis.text = ggplot2::element_text(colour = "#293849"),
      plot.title = ggplot2::element_text(face = "bold", size = 17),
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#465568"),
      legend.position = "bottom", legend.box = "vertical",
      legend.title = ggplot2::element_text(face = "bold", size = 9),
      legend.text = ggplot2::element_text(size = 9),
      plot.margin = ggplot2::margin(12, 15, 10, 12))
}

# Both heatmaps use the same supercategory palette in either ordering.
lisa_contact_band_scale <- function(groups, width) {
  parents <- unique(groups[c("supercategory_id", "supercategory_name")])
  parents$key <- paste0("parent:", parents$supercategory_id)
  palette <- grDevices::hcl.colors(nrow(parents), "Dark 3")
  palette[parents$supercategory_id == ""] <- "#7D8792"
  # A fixed-aspect matrix with long y labels can have a narrow panel;
  # fit the legend inside that panel on the smaller figure formats.
  columns <- if (width < 10) 2L else 4L
  ggplot2::scale_colour_manual("Supercategory", values = stats::setNames(palette, parents$key),
    breaks = parents$key, labels = lisa_contact_wrap(parents$supercategory_name, 30L),
    guide = ggplot2::guide_legend(nrow = ceiling(nrow(parents) / columns), order = 2))
}

lisa_contact_save_pages <- function(pages, out_dir, stem, previews = seq_along(pages), record_empty = TRUE, compress = FALSE) {
  keys <- vapply(pages, "[[", character(1L), "key")
  png_names <- paste0(stem, keys, ".png")
  png_names[setdiff(seq_along(pages), previews)] <- NA_character_
  pdf_name <- paste0(stem, ".pdf")
  source_name <- paste0(stem, "_source.tsv")
  lisa_assert_report_paths(c(stats::na.omit(png_names), pdf_name, paste0(source_name, ".gz")))
  sources <- lapply(seq_along(pages), function(i) {
    data <- pages[[i]]$source
    reason <- pages[[i]]$reason
    if (!nrow(data) && record_empty) data <- data[NA_integer_, , drop = FALSE]
    n <- nrow(data)
    cbind(data.frame(page = rep(i, n), png = rep(png_names[[i]], n), reason = rep(reason, n)), data)
  })
  source_path <- lisa_contact_write_tsv(file.path(out_dir, source_name), function(con) {
    lisa_write_figure_source_tsv(do.call(rbind, sources), con)
  }, compress = compress, run_root = out_dir)
  draw <- function(page) {
    if (is.function(page$plot)) {
      grid::grid.newpage()
      page$plot()
    } else {
      print(page$plot)
    }
  }
  pdf <- file.path(out_dir, pdf_name)
  lisa_guarded_write(pdf, function(path) {
    grDevices::cairo_pdf(path, width = max(vapply(pages, "[[", numeric(1L), "width")),
      height = max(vapply(pages, "[[", numeric(1L), "height")), bg = "white")
    on.exit(grDevices::dev.off())
    for (page in pages) draw(page)
  }, run_root = out_dir)
  png <- rep(NA_character_, length(pages))
  png[previews] <- file.path(out_dir, png_names[previews])
  for (i in previews) {
    page <- pages[[i]]
    lisa_guarded_write(png[[i]], function(path) {
      grDevices::png(path, width = page$width, height = page$height, units = "in",
        res = 160, type = "cairo", bg = "white")
      on.exit(grDevices::dev.off())
      draw(page)
    }, run_root = out_dir)
  }
  data.frame(figure = stem, page = seq_along(pages), png = png, pdf = pdf,
    source = source_path, reason = vapply(pages, "[[", character(1L), "reason"))
}
