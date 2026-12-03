# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.


lisa_contact_module_figures <- function(tables, groups, direction, type, max_modules, top_core, no_categories) {
  title <- paste(tools::toTitleCase(type), "modules")
  meta <- stats::setNames(tables$meta$value, tables$meta$key)
  note <- lisa_contact_network_note(meta)
  # The selected children determine the pages; the network is still
  # measured on the union of all children of a supercategory.
  ids <- lisa_contact_module_scope_ids(groups, type)
  label_field <- paste0(type, "_name")
  id_field <- paste0(type, "_id")
  schema <- data.frame(kind = character(), scope_type = character(), scope_id = character(),
    scope_name = character(), direction = character(), omitted_modules = integer(),
    isolated_sets = integer(), module_id = character(), module_label = character(),
    module_keywords = character(), medoid_set_id = character(), module_size = integer(),
    card_position = integer(), set_id = character(), set_name = character(),
    category_id = character(), category_name = character(), colour_key = character(),
    set_label = character(), collection_tag = character(), nes = numeric(), node_number = integer(),
    is_medoid = logical(), le_n = integer(), x = numeric(), y = numeric(),
    draw_x = numeric(), draw_y = numeric(), badge_x = numeric(), badge_y = numeric(),
    set_b = character(), jaccard = numeric(), edge_width = numeric(), edge_alpha = numeric(),
    xend = numeric(), yend = numeric(), draw_xend = numeric(), draw_yend = numeric(), gene = character(), n_sets_with_gene = integer(),
    n_sets_measurable = integer(), fraction = numeric(), gene_stat = numeric(),
    gene_rank = numeric(), stat_source = character(), log2FC = numeric(), padj = numeric(),
    core_position = integer())
  if (!length(ids)) {
    reason <- if (!nrow(groups)) no_categories else "No supercategory contains at least two selected categories."
    return(list(lisa_contact_empty_page(title, direction, reason, schema, "_01",
      caption = lisa_contact_wrap(note, 105L))))
  }
  rows_by_scope <- lapply(tables[c("layout", "modules", "module_labels", "pairs", "core")], function(tbl) {
    rows <- which(tbl$scope_type == type & tbl$direction == direction & tbl$scope_id %in% ids)
    split(rows, tbl$scope_id[rows])
  })
  lapply(seq_along(ids), function(page) {
    id <- ids[[page]]
    name <- groups[[label_field]][match(id, groups[[id_field]])]
    key <- sprintf("_%02d", page)
    subject <- paste0(title, ": ", name)
    scoped <- lapply(names(rows_by_scope), function(name) {
      tables[[name]][rows_by_scope[[name]][[id]], , drop = FALSE]
    })
    names(scoped) <- names(rows_by_scope)

    labels <- scoped$module_labels[scoped$module_labels$n_sets >= 2L, ]
    labels <- labels[lisa_evidence_order(-labels$n_sets, labels$module_id), ]
    cards <- utils::head(labels, max_modules)
    shown <- cards$module_id
    isolated <- sum(scoped$modules$isolated)
    # Omitted modules include non-isolated singletons. Count isolated
    # singleton modules separately so every hidden set has one summary.
    omitted <- nrow(labels) - nrow(cards) + sum(scoped$modules$module_size == 1L &
      !scoped$modules$isolated)
    counts <- sprintf("%d shown; + %d more modules, %d isolated sets; full list in modules.tsv",
      nrow(cards), omitted, isolated)

    nodes <- scoped$layout[scoped$layout$module_id %in% shown, c("module_id", "set_id", "x", "y")]
    nodes <- lisa_gene_evidence_sort(nodes, c("module_id", "set_id"))
    at <- match(nodes$set_id, tables$sets$set_id)
    nodes$set_name <- tables$sets$set_name[at]
    nodes$le_n <- tables$sets$le_n[at]
    nodes$nes <- tables$sets$nes[at]
    nodes <- cbind(nodes, lisa_contact_set_display(nodes$set_id, nodes$set_name, meta[["collection"]]))
    nodes$is_medoid <- nodes$set_id == cards$medoid_set_id[match(nodes$module_id, shown)]
    if (nrow(nodes)) {
      groups_of_nodes <- split(nodes, nodes$module_id)
      nodes <- do.call(rbind, lapply(groups_of_nodes, lisa_contact_numbered_layout))
    } else {
      nodes[c("node_number", "draw_x", "draw_y", "badge_x", "badge_y")] <-
        list(integer(), numeric(), numeric(), numeric(), numeric())
    }
    if (type == "category") {
      nodes$category_id <- rep(id, nrow(nodes))
      nodes$category_name <- rep(name, nrow(nodes))
      nodes$colour_key <- nodes$module_id
    } else {
      assign <- tables$assign[tables$assign$supercategory_id %in% id, ]
      child <- split(assign$category_id, assign$set_id)
      categories <- lapply(child[nodes$set_id], lisa_gene_contacts_ids)
      nodes$category_id <- vapply(categories, paste, character(1L), collapse = ";")
      multiple <- lengths(categories) > 1L
      nodes$colour_key <- ifelse(multiple, "multiple", paste0("child:", nodes$category_id))
      nodes$category_name <- assign$category_name[match(nodes$category_id, assign$category_id)]
      nodes$category_name[multiple] <- "Multiple child categories"
      missing <- is.na(nodes$category_name) | !nzchar(nodes$category_name)
      nodes$category_name[missing] <- nodes$category_id[missing]
    }

    from <- match(scoped$pairs$set_a, nodes$set_id)
    to <- match(scoped$pairs$set_b, nodes$set_id)
    keep <- which(scoped$pairs$edge & nodes$module_id[from] == nodes$module_id[to])
    from <- from[keep]
    to <- to[keep]
    jaccard <- scoped$pairs$jaccard[keep]
    segments <- data.frame(module_id = nodes$module_id[from], set_id = nodes$set_id[from],
      set_b = nodes$set_id[to], x = nodes$x[from], y = nodes$y[from],
      draw_x = nodes$draw_x[from], draw_y = nodes$draw_y[from],
      xend = nodes$x[to], yend = nodes$y[to], jaccard = jaccard,
      edge_width = 1.5 * jaccard, edge_alpha = .85 * jaccard)
    network_edges <- data.frame(draw_xend = nodes$draw_x[to], draw_yend = nodes$draw_y[to])
    segments <- cbind(segments, network_edges)
    segments <- lisa_gene_evidence_sort(segments, c("module_id", "set_id", "set_b"))
    cores <- scoped$core[scoped$core$is_core & scoped$core$module_id %in% shown, ]
    cores <- cores[lisa_contact_de_order(cores, cores$module_id, -cores$fraction,
      padj_available = "available" %in% tables$meta$value[tables$meta$key == "padj_status"]), c("module_id", "gene", "n_sets_with_gene", "n_sets_measurable",
        "fraction", "gene_stat", "gene_rank", "stat_source", "log2FC", "padj")]
    cores$core_position <- sequence(lengths(split(cores$gene, cores$module_id)))
    cores <- cores[cores$core_position <= top_core, ]

    records <- lapply(list(node = nodes, edge = segments, core = cores, page = data.frame(scope_id = id)),
      function(data) {
        row <- schema[rep(NA_integer_, nrow(data)), , drop = FALSE]
        row[names(data)] <- data
        at <- match(row$module_id, shown)
        row$module_label <- cards$label[at]
        row$module_keywords <- cards$keywords[at]
        row$medoid_set_id <- cards$medoid_set_id[at]
        row$module_size <- cards$n_sets[at]
        row$card_position <- at
        row
      })
    for (kind in names(records)) records[[kind]]$kind <- rep(kind, nrow(records[[kind]]))
    source <- do.call(rbind, records)
    source$scope_type <- type
    source$scope_id <- id
    source$scope_name <- name
    source$direction <- direction
    source$omitted_modules <- omitted
    source$isolated_sets <- isolated
    if (!nrow(cards)) {
      reason <- if (!nrow(scoped$modules)) "No measurable leading edges in this scope." else
        "No modules contain at least two gene sets."
      return(lisa_contact_empty_page(subject, direction, reason, source, key,
        caption = paste(lisa_contact_wrap(counts, 87L), lisa_contact_wrap(note, 105L), sep = "\n")))
    }
    lisa_contact_module_page(nodes, segments, cores, cards, subject, direction, type, counts, source, key, note)
  })
}

lisa_contact_network_note <- function(meta) {
  threshold <- as.numeric(meta["min_similarity"])
  if (!is.finite(threshold)) return("")
  percent <- format(100 * threshold, trim = TRUE, digits = 12)
  denominator <- if (identical(unname(meta["similarity"]), "overlap"))
    "the genes in the smaller leading edge" else "their combined leading-edge genes"
  gate <- as.numeric(meta["min_intersection"])
  criterion <- paste0(percent, "% of ", denominator)
  if (!is.na(gate) && gate > 1L) criterion <- paste(criterion, "and at least", gate, "genes")
  paste("Dots are gene sets, numbered as in the list.",
    paste0("Lines join gene sets that share at least ", criterion, "; thicker lines share more."),
    "Closer dots share more genes; the axes have no meaning. The ringed gene set names the module.")
}

lisa_contact_extended_note <- "Filled dot: the gene is in the leading edge of that gene set."

lisa_contact_module_network <- function(nodes, edges, palette, max_le) {
  ggplot2::ggplot(nodes, ggplot2::aes(x = .data$draw_x, y = .data$draw_y)) +
    ggplot2::geom_segment(data = edges, ggplot2::aes(xend = .data$draw_xend,
      yend = .data$draw_yend, linewidth = .data$edge_width, alpha = .data$edge_alpha),
      colour = "#52677B", lineend = "round") +
    ggplot2::scale_linewidth_identity() +
    ggplot2::scale_alpha_identity() +
    ggplot2::geom_point(ggplot2::aes(size = .data$le_n, fill = .data$colour_key),
      shape = 21, colour = "white", stroke = .25, alpha = .88) +
    ggplot2::geom_point(data = nodes[nodes$is_medoid, ],
      ggplot2::aes(size = .data$le_n), shape = 21, fill = NA, colour = "#182839",
      stroke = .8) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$badge_x, yend = .data$badge_y),
      colour = "#617385", linewidth = .24) +
    ggplot2::geom_point(ggplot2::aes(x = .data$badge_x, y = .data$badge_y), shape = 21,
      fill = "#F4F8FB", colour = "#A4B3C0", size = 4.25, stroke = .24) +
    ggplot2::geom_text(ggplot2::aes(x = .data$badge_x, y = .data$badge_y,
      label = .data$node_number), size = 2.85, colour = "#182839", fontface = "bold") +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::scale_size_area(limits = c(0, max_le), max_size = 6.3, guide = "none") +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 9, 5, 9))
}

lisa_contact_module_core_plot <- function(cores, max_fc) {
  if (!nrow(cores)) {
    return(ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = "No genes meet the module-core criterion.",
        colour = "#465568", size = 3.6) + ggplot2::theme_void())
  }
  all_shared <- all(cores$fraction == 1)
  measured <- is.finite(cores$log2FC)
  cores$gene <- factor(cores$gene, levels = rev(cores$gene))
  cores$fc_magnitude <- ifelse(measured, abs(cores$log2FC), NA_real_)
  cores$fc_sign <- ifelse(cores$log2FC < 0, "Negative",
    ifelse(cores$log2FC > 0, "Positive", "Zero"))
  cores$fc_label <- lisa_contact_de_format(cores$log2FC, "log2FC")
  cores$padj_label <- lisa_contact_de_format(cores$padj, "padj")
  ggplot2::ggplot(cores, ggplot2::aes(x = .data$fraction, y = .data$gene)) +
    ggplot2::geom_point(data = cores[measured, ],
      ggplot2::aes(size = .data$fc_magnitude, colour = .data$fc_sign)) +
    ggplot2::geom_point(data = cores[!measured, ], size = 2, shape = 1, colour = "#687581") +
    ggplot2::geom_text(ggplot2::aes(label = .data$fc_label), x = 1.20, size = 2.45, colour = "#465568") +
    ggplot2::geom_text(ggplot2::aes(label = .data$padj_label), x = 1.51, size = 2.45, colour = "#465568") +
    ggplot2::scale_size_continuous(range = c(1.5, 4.1), limits = c(0, max_fc), guide = "none") +
    ggplot2::scale_colour_manual(values = c(Negative = "#B94B25", Positive = "#2070A2",
      Zero = "#566473"), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 1.64), breaks = c(0, .25, .5, .75, 1, 1.20, 1.51),
      labels = c("0", "25%", "50%", "75%", "100%", "log2FC", "padj"),
      expand = ggplot2::expansion(add = c(.015, .04))) +
    ggplot2::labs(title = if (all_shared) "Core genes | All shown in 100% of sets"
      else "Core genes | Fraction of sets", x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9, colour = "#465568"),
      axis.text.y = ggplot2::element_text(colour = "#182839"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 13, 5, 5))
}

lisa_contact_module_page <- function(nodes, segments, cores, cards, title, direction,
    type, counts, source, key, note) {
  title <- lisa_contact_wrap(title, 82L)
  keys <- unique(nodes[c("colour_key", "category_name")])
  keys <- lisa_gene_evidence_sort(keys, "colour_key")
  palette <- stats::setNames(grDevices::hcl.colors(nrow(keys), "Dark 3"), keys$colour_key)
  palette[keys$colour_key[keys$colour_key == "multiple"]] <- "#252A31"
  max_le <- max(nodes$le_n)
  fc_extent <- max(c(0, abs(cores$log2FC[is.finite(cores$log2FC)])))
  card_rows <- lapply(cards$module_id, function(id) {
    genes <- cores[cores$module_id == id, ]
    sets <- nodes[nodes$module_id == id, ]
    sets <- sets[order(sets$node_number), ]
    list(sets = sets, network = lisa_contact_module_network(sets,
      segments[segments$module_id == id, ], palette, max_le),
      core = lisa_contact_module_core_plot(genes, max(1e-12, fc_extent)), n = nrow(genes))
  })

  header_height <- 1.47 + .23 * grepl("\n", title)
  row_heights <- vapply(card_rows, function(row)
    max(2.64, .94 + .181 * nrow(row$sets), 1.04 + .145 * row$n), numeric(1L))
  legend_labels <- lisa_contact_wrap(keys$category_name, 33L)
  legend_height <- if (type == "category") 0 else .31 + .34 * ceiling(nrow(keys) / 3)
  height <- header_height + sum(row_heights) + legend_height + .10
  width <- 13.5
  text_at <- function(label, x, y, fontsize, colour = "#465568", face = "plain",
      yjust = "centre") {
    grid::textGrob(label, x = x, y = y, just = c("left", yjust),
      gp = grid::gpar(fontsize = fontsize, col = colour, fontface = face, lineheight = 1))
  }
  header <- grid::grobTree(
    text_at(title, .027, .92, 17, "#182839", "bold", "top"),
    text_at(paste0(tools::toTitleCase(direction), " enrichment | ", counts), .027, .52, 10),
    text_at(lisa_contact_wrap(note, 140L), .027, .42, 9, yjust = "top"),
    text_at("log2FC: blue positive, orange negative, grey zero, open if unavailable; size shows magnitude.",
      .027, .10, 9))
  legend <- NULL
  if (type == "supercategory") {
    n <- seq_len(nrow(keys))
    x <- .035 + .32 * ((n - 1L) %% 3L)
    y <- 1 - (.36 + .34 * ((n - 1L) %/% 3L)) / legend_height
    legend <- grid::grobTree(text_at("Child category", .027, 1 - .11 / legend_height,
      9, "#182839", "bold"),
      grid::pointsGrob(x, y, pch = 16, size = grid::unit(2.5, "mm"),
        gp = grid::gpar(col = unname(palette[keys$colour_key]))),
      text_at(legend_labels, x + .014, y, 9))
  }
  # Each list row has independent columns, so numbers and metadata line
  # up even for long names; the network and the core keep their own space.
  set_list <- function(sets, body_height) {
    y <- 1 - (.34 + .181 * (seq_len(nrow(sets)) - 1L)) / body_height
    grid::grobTree(
      text_at("Gene set", .067, 1 - .145 / body_height, 9, "#465568", "bold"),
      text_at("Collection", .704, 1 - .145 / body_height, 9, "#465568", "bold"),
      text_at("NES", .868, 1 - .145 / body_height, 9, "#465568", "bold"),
      text_at("LE n", .948, 1 - .145 / body_height, 9, "#465568", "bold"),
      text_at(paste0(sets$node_number, " \u00b7"), .010, y, 10, "#182839", "bold"),
      text_at(sets$set_label, .067, y, 10, "#182839"),
      text_at(sets$collection_tag, .704, y, 8.7),
      text_at(sprintf("%+.2f", sets$nes), .868, y, 8.7),
      text_at(as.character(sets$le_n), .948, y, 8.7))
  }
  layout <- grid::grid.layout(2 + 2 * nrow(cards), 3,
    widths = grid::unit(c(2.60, 6.15, 4.75), "in"),
    heights = grid::unit(c(header_height, as.vector(rbind(.49, row_heights - .49)),
      legend_height + .10), "in"))
  placed <- function(grob, row, col) {
    grid::grobTree(grob, vp = grid::viewport(layout.pos.row = row, layout.pos.col = col))
  }
  # Construct plot grobs on the destination device; the viewport also
  # keeps shorter PDF pages from stretching their module cards.
  plot <- function() {
    grobs <- lapply(seq_len(nrow(cards)), function(i) {
      card <- cards[i, ]
      heading <- sprintf("%s \u00b7 %s \u00b7 %d sets", sub("^M0+", "M", card$module_id),
        card$label, card$n_sets)
      bar <- grid::grobTree(
        grid::rectGrob(x = .5, width = .95, gp = grid::gpar(fill = "#EDF2F5", col = NA)),
        text_at(heading, .04, .70, 11, "#182839", "bold"),
        text_at(card$keywords, .04, .25, 9))
      grid::grobTree(placed(bar, 2 * i, 1:3),
        placed(ggplot2::ggplotGrob(card_rows[[i]]$network), 2 * i + 1, 1),
        placed(set_list(card_rows[[i]]$sets, row_heights[i] - .49), 2 * i + 1, 2),
        placed(ggplot2::ggplotGrob(card_rows[[i]]$core), 2 * i + 1, 3))
    })
    grobs <- c(list(placed(header, 1, 1:3)), grobs)
    if (!is.null(legend)) grobs <- c(grobs, list(placed(legend, 2 + 2 * nrow(cards), 1:3)))
    grid::grid.draw(do.call(grid::grobTree, c(grobs,
      list(vp = grid::viewport(y = 1, just = c("centre", "top"), height = grid::unit(height, "in"),
        layout = layout)))))
  }
  list(plot = plot, source = source, reason = "", key = key, width = width, height = height)
}

#' Select the scopes shared by the regular and extended static module cards
#' @noRd
lisa_contact_module_scope_ids <- function(groups, type) {
  if (type == "category") return(groups$category_id)
  parents <- groups$supercategory_id[nzchar(groups$supercategory_id)]
  unique(parents[duplicated(parents)])
}
