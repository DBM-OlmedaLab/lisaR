# Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3.

#' Resolve the initial contrast view without adding a column to legacy indexes
#' @noRd
lisa_contrast_expected_direction <- function(value = NULL, missing_ok = TRUE) {
  if (missing_ok && (is.null(value) || (is.character(value) && length(value) == 1L &&
      (is.na(value) || !nzchar(value))))) return("all")
  if (!is.character(value) || length(value) != 1L || !value %in% c("all", "same", "opposite"))
    stop("expected_direction must be all, same, or opposite.", call. = FALSE)
  value
}

#' Fetch coherent A/B measurements and classify by log2 fold change
#' @noRd
lisa_contrast_gene_values <- function(genes, a, b) {
  side <- function(unit) {
    values <- unit$statistics
    if (is.null(values)) values <- unit$genes
    columns <- lisa_gene_contacts_stat_columns(genes, values)
    columns$gene_stat[!is.finite(columns$gene_stat)] <- NA_real_
    columns
  }
  x <- side(a); y <- side(b)
  both <- is.finite(x$log2FC) & is.finite(y$log2FC)
  class <- rep("unavailable", length(genes))
  class[which(is.finite(x$log2FC) & !both)] <- "A only"
  class[which(is.finite(y$log2FC) & !both)] <- "B only"
  class[which(both & sign(x$log2FC) == sign(y$log2FC))] <- "same sign"
  class[which(both & sign(x$log2FC) * sign(y$log2FC) == -1)] <- "opposite sign"
  class[which(both & xor(x$log2FC == 0, y$log2FC == 0))] <- "zero on one side"
  data.frame(log2FC_a = x$log2FC, padj_a = x$padj, log2FC_b = y$log2FC, padj_b = y$padj,
    statistic_a = x$gene_stat, statistic_b = y$gene_stat,
    gene_rank_a = x$gene_rank, gene_rank_b = y$gene_rank,
    stat_source_a = x$stat_source, stat_source_b = y$stat_source, sign_class = class)
}

#' Build the reusable set and leading-edge inputs, without filtering by NES
#' @noRd
lisa_contrast_joint_inputs <- function(evidence, a, b) {
  paired <- evidence$sets
  edges <- evidence$leading_edges
  ids <- lisa_gene_contacts_ids(paired$pathway)
  sets <- paired[match(ids, paired$pathway), , drop = FALSE]
  keep <- lisa_contrast_evidence_bool(sets$significant_a) |
    lisa_contrast_evidence_bool(sets$significant_b)
  sets <- sets[keep, , drop = FALSE]
  ids <- ids[keep]
  nodes <- data.frame(set_id = ids)
  leading <- list()
  for (side in c("a", "b")) {
    significant <- lisa_contrast_evidence_bool(sets[[paste0("significant_", side)]])
    nes <- lisa_evidence_num(sets[[paste0("NES_", side)]])
    local <- edges[edges$side == side & edges$pathway %in% ids[significant], ]
    by_set <- lapply(split(as.character(local$symbol), as.character(local$pathway)), lisa_gene_contacts_ids)
    leading[[side]] <- stats::setNames(by_set[match(ids, names(by_set))], ids)
    recorded <- sets[[paste0("leading_edge_state_", side)]] %in% c("recorded", "empty")
    nodes[[paste0("nes_", side)]] <- nes
    nodes[[paste0("significant_", side)]] <- significant
    nodes[[paste0("le_", side)]] <- ifelse(significant & recorded, lengths(leading[[side]]), NA_integer_)
    nodes[[paste0("colour_", side)]] <- ifelse(!significant | nes %in% 0, "#a2aab5",
      ifelse(nes > 0, "#bb3434", "#2863a1"))
  }
  direction <- rep("one_side", length(ids))
  both <- nodes$significant_a & nodes$significant_b
  direction[both] <- "zero_nes"
  direction[which(both & sign(nodes$nes_a) == sign(nodes$nes_b) & nodes$nes_a != 0)] <- "same"
  direction[which(both & sign(nodes$nes_a) * sign(nodes$nes_b) == -1)] <- "opposite"
  nodes$relation <- direction
  union_le <- Map(function(x, y) lisa_gene_contacts_ids(as.character(c(x, y))), leading$a, leading$b)
  nodes$le_n <- lengths(union_le)
  names <- c(stats::setNames(a$sets$set_name, a$sets$set_id),
    stats::setNames(b$sets$set_name, b$sets$set_id))
  names <- names[!is.na(names) & nzchar(names)]
  set_names <- as.character(names[ids])
  set_names[is.na(set_names)] <- ids[is.na(set_names)]
  if (length(ids)) {
    nodes <- cbind(nodes, lisa_contact_set_display(ids, set_names, evidence$metadata$collection))
  } else {
    nodes$set_label <- nodes$collection_tag <- character()
  }
  genes <- lisa_gene_contacts_ids(as.character(unlist(union_le, use.names = FALSE)))
  values <- cbind(data.frame(gene = genes), lisa_contrast_gene_values(genes, a, b))
  list(nodes = nodes, leading = leading, union_le = union_le, values = values,
    set_names = stats::setNames(set_names, ids), padj_available = lisa_contrast_padj_available(a, b))
}

#' Compute one scope and one view, including numbered layouts and gene scores
#' @noRd
lisa_contrast_joint_scope <- function(inputs, type, id, view, members, assign, params) {
  nodes <- inputs$nodes
  ids <- nodes$set_id[nodes$set_id %in% members & (view == "all" | nodes$relation == view)]
  scope <- lisa_gene_contacts_scope(type, id, view, ids, inputs$union_le[ids], assign,
    data.frame(gene = character(), gene_stat = numeric(), gene_rank = numeric(),
      stat_source = character()), params, inputs$set_names)
  # LE-less significant sets are singletons. They contribute a node but
  # never create a pair or a core gene.
  labels <- scope$module_labels
  module_nodes <- split(seq_len(nrow(scope$layout)), scope$layout$module_id)
  within <- scope$pairs
  module <- stats::setNames(scope$modules$module_id, scope$modules$set_id)
  within <- within[which(within$edge & module[within$set_a] == module[within$set_b]), ]
  edges <- split(seq_len(nrow(within)), module[within$set_a])
  core <- split(seq_len(nrow(scope$core)), scope$core$module_id)
  cards <- lapply(seq_len(nrow(labels)), function(i) {
    label <- labels[i, ]
    key <- label$module_id
    n <- scope$layout[module_nodes[[key]], c("set_id", "x", "y")]
    n <- cbind(n, nodes[match(n$set_id, nodes$set_id), setdiff(names(nodes), "set_id")])
    n <- lisa_contact_numbered_layout(n)
    n <- n[order(n$node_number), , drop = FALSE]
    n$medoid <- n$set_id == label$medoid_set_id
    rownames(n) <- NULL
    e <- within[edges[[key]], c("set_a", "set_b", "intersection_n", "jaccard", "overlap_coef")]
    e$similarity <- if (params$similarity == "jaccard") e$jaccard else e$overlap_coef
    if (params$min_similarity == 0 && params$min_intersection == 1L && nrow(n) > 1L) {
      pairs <- utils::combn(sort(n$set_id, method = "radix"), 2L)
      missing <- !paste(pairs[1L, ], pairs[2L, ]) %in% paste(e$set_a, e$set_b)
      count <- sum(missing)
      e <- rbind(e, data.frame(set_a = pairs[1L, missing], set_b = pairs[2L, missing],
        intersection_n = rep(0L, count), jaccard = rep(0, count),
        overlap_coef = rep(0, count), similarity = rep(0, count)))
    }
    g <- scope$core[core[[key]], c("gene", "n_sets_with_gene", "fraction", "is_core")]
    counts <- lapply(inputs$leading, function(side) {
      flat <- unlist(side[n$set_id], use.names = FALSE)
      tabulate(match(flat, g$gene), nrow(g))
    })
    g$fraction_a <- counts$a / nrow(n)
    g$fraction_b <- counts$b / nrow(n)
    g <- cbind(g, inputs$values[match(g$gene, inputs$values$gene), -1L, drop = FALSE])
    g <- g[lisa_contrast_contact_gene_order(g, inputs$padj_available), , drop = FALSE]
    rownames(g) <- NULL
    list(id = key, label = label$label, nodes = n, edges = e, genes = g)
  })
  list(n_sets = length(ids), cards = cards)
}
