# Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3.

#' Build the side-coded gene-by-set source for one extended PDF page
#' @noRd
lisa_joint_incidence <- function(genes, nodes, leading) {
  incidence <- function(side) {
    vapply(nodes$set_id, function(id) genes$gene %in% side[[id]], logical(nrow(genes)))
  }
  code <- c("", "A", "B", "both")[1L + as.vector(incidence(leading$a)) +
    2L * as.vector(incidence(leading$b))]
  i <- rep(seq_len(nrow(genes)), times = nrow(nodes))
  j <- rep(seq_len(nrow(nodes)), each = nrow(genes))
  data.frame(genes[i, , drop = FALSE],
    nodes[j, c("node_number", "set_id", "set_label")], leading_edge = code,
    row.names = NULL)
}

#' Draw a module or one block of its expanded gene table
#' @noRd
lisa_joint_figure_page <- function(title, subtitle, nodes, genes, edges, incidence = NULL, side_labels = list(A = "A", B = "B")) {
  txt <- function(x, y, label, size = 9, just = "left", bold = FALSE) {
    grid::grid.text(label, x, y, just = just,
      gp = grid::gpar(fontsize = size, fontface = if (bold) "bold" else "plain"))
  }
  fmt <- function(x) ifelse(is.na(x), "-", sprintf("%.3g", x))
  txt(.04, .95, title, 15, bold = TRUE)
  txt(.04, .91, subtitle, 10)
  txt(.04, .85, lisa_contact_wrap(paste0("A: ", side_labels$A, " | B: ", side_labels$B), 155L), 8)
  de_heads <- c("log2FC A", "padj A", "log2FC B", "padj B", "Class")
  de <- function(genes, x, y, size = 8) {
    for (i in seq_len(4L)) {
      field <- c("log2FC", "padj")[(i - 1L) %% 2L + 1L]
      side <- if (i <= 2L) "a" else "b"
      txt(x[[i]], y, lisa_contact_de_format(genes[[paste0(field, "_", side)]], field), size)
    }
    txt(x[[5L]], y, genes$sign_class, size - 1)
  }
  if (!is.null(incidence)) {
    txt(.04, .875, "A / B / both: side with the gene in the leading edge of that set")
    y <- .81 - .017 * seq_len(nrow(genes))
    x <- if (nrow(nodes) == 1L) .43 else seq(.18, .56, length.out = nrow(nodes))
    txt(.04, .81, "Gene", bold = TRUE)
    txt(x, .81, nodes$node_number, just = "centre", bold = TRUE)
    positions <- c(.59, .66, .73, .80, .88)
    txt(positions, .81, de_heads, 8, bold = TRUE)
    txt(.04, y, genes$gene, 8)
    de(genes, positions, y)
    txt(x[match(incidence$node_number, nodes$node_number)],
      y[match(incidence$gene, genes$gene)], incidence$leading_edge, 8, just = "centre")
    key <- seq_len(nrow(nodes)) - 1L
    txt(.04 + .48 * (key %/% 8L), .112 - .0105 * (key %% 8L),
      paste(nodes$node_number, nodes$set_label), 7)
    return(invisible(NULL))
  }
  txt(.04, .875, "Left = A; right = B. Red = positive NES; blue = negative NES; grey = not significant.")
  grid::pushViewport(grid::viewport(x = .045, y = .41, just = c("left", "bottom"),
    width = grid::unit(4.5, "in"), height = grid::unit(4.5, "in")))
  a <- match(edges$set_a, nodes$set_id)
  b <- match(edges$set_b, nodes$set_id)
  if (length(a)) grid::grid.segments(nodes$draw_x[a], nodes$draw_y[a], nodes$draw_x[b],
    nodes$draw_y[b], gp = grid::gpar(col = "#9caebc", lwd = .6 + 3 * edges$similarity))
  grid::grid.segments(nodes$draw_x, nodes$draw_y, nodes$badge_x, nodes$badge_y,
    gp = grid::gpar(col = "#687785"))
  for (i in seq_len(nrow(nodes))) {
    r <- .014 + .024 * sqrt(nodes$le_n[[i]] / max(1, nodes$le_n))
    for (side in c("a", "b")) {
      theta <- if (side == "a") seq(pi / 2, 3 * pi / 2, length.out = 33) else
        seq(-pi / 2, pi / 2, length.out = 33)
      grid::grid.polygon(nodes$draw_x[[i]] + r * cos(theta), nodes$draw_y[[i]] + r * sin(theta),
        gp = grid::gpar(fill = nodes[[paste0("colour_", side)]][[i]], col = NA))
    }
    grid::grid.circle(nodes$draw_x[[i]], nodes$draw_y[[i]], r,
      gp = grid::gpar(col = "#263d51", lwd = if (nodes$medoid[[i]]) 2.4 else .65))
  }
  grid::grid.circle(nodes$badge_x, nodes$badge_y, .017,
    gp = grid::gpar(fill = "white", col = "#687785"))
  txt(nodes$badge_x, nodes$badge_y, nodes$node_number, 7, just = "centre")
  grid::popViewport()
  y <- .81 - .019 * seq_len(min(20L, nrow(nodes)))
  n <- utils::head(nodes, 20L)
  txt(c(.42, .69, .78, .86, .93), .81, c("Gene set / collection", "NES A", "NES B", "LE A", "LE B"),
    9, bold = TRUE)
  txt(.42, y, paste0(n$node_number, ". ", n$set_label, " (", n$collection_tag, ")"), 7)
  txt(.69, y, fmt(n$nes_a), 8)
  txt(.78, y, fmt(n$nes_b), 8)
  txt(.86, y, fmt(n$le_a), 8)
  txt(.93, y, fmt(n$le_b), 8)
  if (nrow(nodes) > nrow(n))
    txt(.42, min(y) - .024, "Remaining sets are listed in the source TSV and extended PDF.", 8)
  g <- utils::head(genes[genes$is_core, ], 10L)
  if (nrow(g)) {
    y <- .30 - .022 * seq_len(nrow(g))
    txt(.04, .34, "Core genes", 11, bold = TRUE)
    positions <- c(.49, .58, .67, .76, .86)
    txt(c(.04, .23, .36, positions), .30,
      c("Gene", "Fraction A", "Fraction B", de_heads), bold = TRUE)
    txt(.04, y, g$gene)
    txt(.23, y, sprintf("%.0f%%", 100 * g$fraction_a))
    txt(.36, y, sprintf("%.0f%%", 100 * g$fraction_b))
    de(g, positions, y, 9)
  }
  invisible(NULL)
}

#' Align node, edge and gene rows into one reproducible source table
#' @noRd
lisa_joint_figure_source <- function(nodes, edges, genes) {
  parts <- list(node = nodes, edge = edges, gene = genes)
  fields <- unique(unlist(lapply(parts, names), use.names = FALSE))
  do.call(rbind, lapply(names(parts), function(kind) {
    x <- parts[[kind]]
    for (field in setdiff(fields, names(x))) x[[field]] <- rep(NA, nrow(x))
    cbind(record = rep(kind, nrow(x)), x[fields])
  }))
}

#' Publish the PDF families, previews and their exact source indexes
#' @noRd
lisa_contrast_joint_figures <- function(cards, catalog, leading, params, output_dir, side_labels = list(A = "A", B = "B")) {
  out <- file.path(output_dir, "figures")
  views <- c(all = "All", same = "Same direction", opposite = "Opposite direction")
  keys <- c(category = "category_id", supercategory = "macrogroup_id")
  labels <- c(category = "category_display_name", supercategory = "macrogroup_name")
  paths <- outer(paste0("joint_", names(keys), "_"), names(views), paste0)
  suffixes <- c(".pdf", ".png", "_source.tsv.gz", "_full.pdf", "_full.png", "_full_source.tsv.gz")
  lisa_assert_report_paths(file.path("report_pages", "contrast_evidence",
    basename(dirname(output_dir)), basename(output_dir), "figures",
    c("index.tsv", as.vector(outer(paths, suffixes, paste0)))))
  lisa_guarded_dir_create(out)
  page <- function(title, subtitle, nodes, genes, edges, source, incidence = NULL) {
    force(title); force(subtitle); force(nodes); force(genes); force(edges); force(incidence)
    list(width = 13, height = 10, key = "", reason = "", source = source,
      plot = function() lisa_joint_figure_page(title, subtitle, nodes, genes, edges, incidence, side_labels))
  }
  results <- list()
  for (type in names(keys)) for (view in names(views)) {
    regular <- full <- list()
    stem <- paste("joint", type, view, sep = "_")
    # Sort by size first so the preview shows an informative network.
    groups <- cards[[type]]
    modules <- unlist(lapply(names(groups), function(id) {
      lapply(groups[[id]][[view]]$cards, function(card) c(list(scope_id = id), card))
    }), recursive = FALSE)
    if (length(modules)) modules <- modules[order(-vapply(modules, function(m) nrow(m$nodes), integer(1)),
      method = "radix")]
    for (m in modules) {
      name <- catalog[[labels[[type]]]][match(m$scope_id, catalog[[keys[[type]]]])]
      if (is.na(name) || !nzchar(name)) name <- m$scope_id
      meta <- data.frame(scope_type = type, scope_id = m$scope_id, view = view, module = m$id,
        module_label = m$label, seed = params$seed, similarity_metric = params$similarity,
        min_similarity = params$min_similarity, min_intersection = params$min_intersection,
        linkage = params$linkage, cut_height = params$cut_height, core_fraction = params$core_fraction)
      subtitle <- paste(views[[view]], "|", m$id, m$label)
      rows <- lisa_joint_figure_source(m$nodes, m$edges, m$genes[m$genes$is_core, ])
      regular[[length(regular) + 1L]] <- page(name, subtitle, m$nodes, m$genes,
        m$edges, cbind(meta, rows))
      if (!nrow(m$genes)) next
      for (g in split(seq_len(nrow(m$genes)), ceiling(seq_len(nrow(m$genes)) / 40L))) {
        for (n in split(seq_len(nrow(m$nodes)), ceiling(seq_len(nrow(m$nodes)) / 16L))) {
          genes <- m$genes[g, ]
          nodes <- m$nodes[n, ]
          x <- lisa_joint_incidence(genes, nodes, leading)
          full[[length(full) + 1L]] <- page(name, subtitle, nodes, genes, m$edges,
            cbind(meta, x), x)
        }
      }
    }
    if (!length(regular) || !length(full)) {
      meta <- data.frame(scope_type = character(), scope_id = character(), view = character(),
        module = character(), module_label = character(), seed = integer(), similarity_metric = character(),
        min_similarity = numeric(), min_intersection = integer(), linkage = character(),
        cut_height = numeric(), core_fraction = numeric())
      nodes <- data.frame(set_id = character(), x = numeric(), y = numeric(), nes_a = numeric(),
        significant_a = logical(), le_a = integer(), colour_a = character(), nes_b = numeric(),
        significant_b = logical(), le_b = integer(), colour_b = character(), relation = character(),
        le_n = integer(), set_label = character(), collection_tag = character(), node_number = integer(),
        draw_x = numeric(), draw_y = numeric(), badge_x = numeric(), badge_y = numeric(), medoid = logical())
      edges <- data.frame(set_a = character(), set_b = character(), intersection_n = integer(),
        jaccard = numeric(), overlap_coef = numeric(), similarity = numeric())
      genes <- data.frame(gene = character(), n_sets_with_gene = integer(), fraction = numeric(),
        is_core = logical(), fraction_a = numeric(), fraction_b = numeric())
      genes <- cbind(genes, lisa_contrast_gene_values(character(),
        list(genes = lisa_gene_contacts_tables()$genes), list(genes = lisa_gene_contacts_tables()$genes)))
      empty <- function(source) lisa_contact_empty_page("Joint contrast modules", views[[view]],
        "No leading-edge modules in this view.", cbind(meta, source))
      if (!length(regular)) regular <- list(empty(lisa_joint_figure_source(nodes, edges, genes)))
      if (!length(full)) full <- list(empty(lisa_joint_incidence(genes, nodes, leading)))
    }
    results[[length(results) + 1L]] <- lisa_contact_save_pages(regular, out, stem, 1L, record_empty = FALSE)
    results[[length(results) + 1L]] <- lisa_contact_save_pages(full, out, paste0(stem, "_full"),
      1L, record_empty = FALSE, compress = TRUE)
  }
  results <- do.call(rbind, results)
  index <- unique(rbind(data.frame(figure = basename(results$pdf), source = basename(results$source)),
    data.frame(figure = basename(results$png), source = basename(results$source))))
  index <- lisa_gene_evidence_sort(index[!is.na(index$figure), ], "figure")
  write_lisa_tsv(index, file.path(out, "index.tsv"))
  index
}
