# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

lisa_contact_heat_caption <- function(caption, dropped, width) {
  if (length(dropped)) caption <- c(caption, paste0(
    "Categories with no gene sets in this direction are not shown: ", paste(dropped, collapse = "; "), "."))
  paste(lisa_contact_wrap(caption[nzchar(caption)], width), collapse = "\n")
}

lisa_contact_recurrence_figure <- function(tables, groups, direction, top_genes, no_categories, dropped,
    gene_order = "recurrence") {
  title <- if (gene_order == "specificity") "Leading-edge gene specificity across categories" else
    "Gene recurrence across categories"
  explanation <- if (gene_order == "specificity") paste(
    "Genes ordered by specificity: leading-edge appearances relative to those expected from the gene's set membership.",
    "Only genes in at least 3 gene sets and shared by two categories through different gene sets are shown."
  ) else paste(
    "Tile: enriched gene sets in the category with the gene in their leading edge.",
    "Bar: log2FC (blue positive, orange negative)."
  )
  omitted <- if (gene_order == "recurrence") dropped else character()
  genes <- tables$genes[tables$genes$direction %in% direction, ]
  le <- tables$leading_edges[tables$leading_edges$direction %in% direction, c("gene", "set_id")]
  assign <- tables$assign[tables$assign$category_id %in% groups$category_id, c("set_id", "category_id")]
  genes <- genes[genes$gene %in% le$gene[le$set_id %in% assign$set_id], ]
  genes <- utils::head(lisa_gene_contacts_rank_genes(genes, gene_order,
    "available" %in% tables$meta$value[tables$meta$key == "padj_status"]), top_genes)
  nr <- nrow(genes)
  nc <- nrow(groups)
  source <- cbind(data.frame(direction = rep(direction, nr * nc)),
    genes[rep(seq_len(nr), times = nc), c("gene", "gene_stat", "gene_rank", "stat_source", "log2FC", "padj", "n_cells_between",
      "n_categories", "observed_le", "n_sets_member", "expected_le", "specificity",
      "membership_source"), drop = FALSE],
    groups[rep(seq_len(nc), each = nr), , drop = FALSE],
    data.frame(gene_position = rep(seq_len(nr), nc),
      category_position = rep(seq_len(nc), each = nr), n_sets_with_gene = integer(nr * nc)))
  width <- max(8.5, 3.1 + .39 * nc)
  if (!nr || !nc) {
    reason <- if (!nc) no_categories else "No leading-edge genes were measured in the selected categories."
    if (nc && gene_order == "specificity")
      reason <- if (!any(is.finite(tables$genes$specificity[tables$genes$direction %in% direction])))
        "Ranked membership is unavailable." else "No genes meet the minimum recurrence and contact criteria."
    return(lisa_contact_empty_page(title, direction, reason, source,
      caption = lisa_contact_heat_caption(explanation, omitted, 87L)))
  }
  incidences <- merge(le[le$gene %in% genes$gene, ], assign, by = "set_id", sort = FALSE)
  # Count distinct sets contributing each gene, not multiple assignment rows.
  incidences <- unique(incidences)
  index <- (match(incidences$category_id, groups$category_id) - 1L) * nr +
    match(incidences$gene, genes$gene)
  source$n_sets_with_gene <- tabulate(index, nr * nc)
  finite <- is.finite(genes$log2FC)
  extent <- max(c(0, abs(genes$log2FC[finite])))
  stats <- data.frame(y = seq_len(nr), log2FC = genes$log2FC, xend = rep(-1.7, nr))
  if (extent > 0) stats$xend[finite] <- -1.7 + 1.2 * genes$log2FC[finite] / extent
  bands <- transform(groups, x = seq_len(nc), key = paste0("parent:", groups$supercategory_id))
  caption <- lisa_contact_heat_caption(explanation, omitted, floor(13 * width))
  category_labels <- paste0(groups$category_name, " (", groups$n_sets_measurable, ")")
  plot <- ggplot2::ggplot(source, ggplot2::aes(x = .data$category_position, y = .data$gene_position)) +
    ggplot2::geom_tile(fill = "white", colour = "#E8EDF1", linewidth = .24) +
    ggplot2::geom_tile(data = source[source$n_sets_with_gene > 0L, ],
      ggplot2::aes(fill = .data$n_sets_with_gene), colour = "white", linewidth = .23) +
    ggplot2::geom_segment(data = bands, ggplot2::aes(x = .data$x - .47, xend = .data$x + .47,
      y = .65, yend = .65, colour = .data$key), linewidth = 2.4, inherit.aes = FALSE) +
    ggplot2::geom_vline(xintercept = -1.7, colour = "#D9E0E7", linewidth = .4) +
    ggplot2::geom_segment(data = stats[finite, ], ggplot2::aes(x = -1.7, xend = .data$xend,
      y = .data$y, yend = .data$y), inherit.aes = FALSE, linewidth = 1.8,
      colour = ifelse(stats$log2FC[finite] < 0, "#B94B25", "#2070A2")) +
    ggplot2::geom_point(data = stats[finite & stats$log2FC == 0, ],
      ggplot2::aes(x = -1.7, y = .data$y), inherit.aes = FALSE, size = 1.2, colour = "#566473") +
    ggplot2::geom_point(data = stats[!finite, ], ggplot2::aes(x = -1.7, y = .data$y),
      inherit.aes = FALSE, shape = 4, size = 1.2, colour = "#758291") +
    ggplot2::scale_y_reverse(breaks = seq_len(nr), labels = genes$gene, expand = c(0, .58)) +
    ggplot2::scale_x_continuous(breaks = c(-1.7, seq_len(nc)),
      labels = c("log2FC", lisa_contact_wrap(category_labels, 30L)), expand = c(0, .56)) +
    ggplot2::scale_fill_gradient("Gene sets with the gene in the leading edge",
      low = "#CCDDF0", high = "#13466F", guide = ggplot2::guide_colourbar(order = 1)) +
    lisa_contact_band_scale(groups, width) + lisa_contact_heat_theme() +
    ggplot2::labs(title = title, subtitle = paste(tools::toTitleCase(direction), "enrichment"),
      caption = caption)
  list(plot = plot, source = source, reason = "", key = "",
    width = width, height = max(5.7, 4.7 + .205 * nr) + .15 * lengths(strsplit(caption, "\n", fixed = TRUE)))
}

lisa_contact_matrix_figure <- function(tables, groups, direction, no_categories, dropped) {
  title <- "Category contact matrix"
  keep <- tables$cells$view == "all" & tables$cells$direction == direction
  cells <- tables$cells[keep & tables$cells$category_a %in% groups$category_id &
    tables$cells$category_b %in% groups$category_id, ]
  observed_max <- max(c(0, cells$between_share[cells$status == "evaluated"]), na.rm = TRUE)
  colour_max <- ceiling(observed_max * 100) / 100
  reverse <- cells[cells$category_a != cells$category_b, ]
  reverse[c("category_a", "category_b", "genes_a_n", "genes_b_n")] <-
    reverse[c("category_b", "category_a", "genes_b_n", "genes_a_n")]
  # Side markers refer to the displayed orientation, even on mirrored rows.
  reverse$na_reason <- gsub("a:", "b:", gsub("b:", "SIDE:", reverse$na_reason, fixed = TRUE), fixed = TRUE)
  reverse$na_reason <- gsub("SIDE:", "a:", reverse$na_reason, fixed = TRUE)
  cells <- rbind(cells, reverse)
  nc <- nrow(groups)
  width <- max(8.5, 4.1 + .39 * nc)
  lapply(c(similarity = "_sim", supercategory = "_super"), function(key) {
    type <- if (key == "_sim") "similarity" else "supercategory"
    index <- tables$order$direction == direction & tables$order$view == "all" &
      tables$order$order_type == type
    ranks <- tables$order[index, ]
    ids <- ranks$category_id[order(ranks$position, method = "radix")]
    ids <- ids[ids %in% groups$category_id]
    bands <- groups[match(ids, groups$category_id), , drop = FALSE]
    bands$key <- if (nc) paste0("parent:", bands$supercategory_id) else character()
    bands$x <- seq_len(nc)
    source <- data.frame(order_type = rep(type, nrow(cells)), cells,
      x = match(cells$category_b, ids), y = match(cells$category_a, ids),
      between_share_scale_max = rep(colour_max, nrow(cells)),
      category_a_name = bands$category_name[match(cells$category_a, ids)],
      category_b_name = bands$category_name[match(cells$category_b, ids)],
      supercategory_a = bands$supercategory_id[match(cells$category_a, ids)],
      supercategory_b = bands$supercategory_id[match(cells$category_b, ids)],
      supercategory_a_name = bands$supercategory_name[match(cells$category_a, ids)],
      supercategory_b_name = bands$supercategory_name[match(cells$category_b, ids)])
    source <- lisa_gene_evidence_sort(source, c("y", "x"))
    measured <- source[source$status == "evaluated", ]
    if (!nrow(measured)) {
      reason <- if (!nc) no_categories else "No off-diagonal category pair has measurable support on both sides."
      return(lisa_contact_empty_page(title, direction, reason, source, key,
        caption = ""))
    }
    unmeasured <- source[source$status == "not_evaluable", ]
    diagonal <- source[source$status == "diagonal", ]
    caption <- lisa_contact_heat_caption(
      paste("Number: genes shared by the two categories through different gene sets.",
        "Colour: that number as a fraction of all leading-edge genes in both categories.",
        "Grey: same category. \u00d7: one category has no gene sets in this direction."),
      character(), floor(13 * width))
    plot <- ggplot2::ggplot(source, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_tile(data = diagonal, fill = "#BCC4CB", colour = "white", linewidth = .3) +
      ggplot2::geom_tile(data = unmeasured, fill = "#F3E9DB", colour = "white", linewidth = .3) +
      ggplot2::geom_point(data = unmeasured, shape = 4, size = 1.8, stroke = .45, colour = "#7A614C") +
      ggplot2::geom_tile(data = measured, ggplot2::aes(fill = .data$between_share),
        colour = "white", linewidth = .3) +
      ggplot2::geom_text(data = measured, ggplot2::aes(label = .data$n_between_sets),
        size = 3.1, colour = ifelse(measured$between_share > .52 * colour_max, "white", "#101D2A")) +
      ggplot2::geom_segment(data = bands, ggplot2::aes(x = .data$x - .47, xend = .data$x + .47,
        y = .33, yend = .33, colour = .data$key), linewidth = 2.4, inherit.aes = FALSE) +
      ggplot2::geom_segment(data = bands, ggplot2::aes(y = .data$x - .47, yend = .data$x + .47,
        x = .33, xend = .33, colour = .data$key), linewidth = 2.4, inherit.aes = FALSE,
        show.legend = FALSE) +
      ggplot2::scale_x_continuous(breaks = seq_len(nc),
        labels = lisa_contact_wrap(bands$category_name, 30L), expand = c(0, .92)) +
      ggplot2::scale_y_reverse(breaks = seq_len(nc),
        labels = lisa_contact_wrap(bands$category_name, 30L), expand = c(0, .92)) +
      ggplot2::scale_fill_gradient(paste0("Distinct-set share (observed max: ",
        format(signif(observed_max, 3L), trim = TRUE), ")"),
        limits = c(0, colour_max),
        low = "#EFF6FA", high = "#164772", guide = ggplot2::guide_colourbar(order = 1)) +
      ggplot2::coord_fixed() + lisa_contact_band_scale(groups, width) + lisa_contact_heat_theme() +
      ggplot2::labs(title = title, subtitle = paste0(tools::toTitleCase(direction),
        " enrichment | ", type, " order"),
        caption = caption)
    list(plot = plot, source = source, reason = "", key = key,
      width = width, height = max(7, 4.4 + .39 * nc) + .15 * lengths(strsplit(caption, "\n", fixed = TRUE)))
  })
}
