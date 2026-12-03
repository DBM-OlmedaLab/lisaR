# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

# The condensed distance layout stores (1,2), (1,3), ..., (2,3), ...
# Generate only shared-gene witnesses; the distance vector is dense only for
# hclust, which needs the distances for pairs with no witness as well.
lisa_gene_contacts_scope <- function(type, id, direction, members, measured, assign, statistics, params, set_names) {
  out <- lisa_gene_contacts_tables()[c("scopes", "pairs", "pair_genes", "modules", "module_labels", "layout", "module_categories", "core")]
  ids <- names(measured)
  n <- length(ids)
  has_le <- lengths(measured) > 0L
  scope <- data.frame(scope_type = type, scope_id = id, direction = direction)
  out$scopes <- cbind(scope, data.frame(n_sets = length(members), n_measurable = sum(has_le),
    n_pairs_total = choose(sum(has_le), 2), n_pairs_nonzero = 0L, n_edges = 0L,
    n_modules = 0L, n_isolated = 0L))
  if (!n) return(out)

  genes <- as.character(unlist(measured, use.names = FALSE))
  postings <- split(rep(seq_len(n), lengths(measured)), genes)
  postings <- postings[lisa_gene_contacts_ids(names(postings)[lengths(postings) > 1L])]
  witnesses <- lapply(postings, function(sets) utils::combn(sets, 2L))
  isolated <- rep(TRUE, n)
  partition <- seq_len(n)
  left <- right <- integer()
  similarity <- numeric()
  shared <- integer()
  if (length(witnesses)) {
    coordinates <- do.call(cbind, witnesses)
    gene <- rep(names(postings), lengths(witnesses) / 2L)
    a <- coordinates[1L, ]
    b <- coordinates[2L, ]
    key <- (a - 1) * n - a * (a - 1) / 2 + b - a
    sorted <- lisa_evidence_order(key, gene)
    groups <- rle(key[sorted])
    first <- sorted[cumsum(groups$lengths)]
    n_a <- lengths(measured)[a[first]]
    n_b <- lengths(measured)[b[first]]
    shared <- groups$lengths
    total <- n_a + n_b - shared
    jaccard <- shared / total
    overlap <- shared / pmin(n_a, n_b)
    similarity <- if (params$similarity == "jaccard") jaccard else overlap
    edge <- similarity >= params$min_similarity & shared >= params$min_intersection
    out$pairs <- cbind(scope, data.frame(set_a = ids[a[first]], set_b = ids[b[first]],
      n_a = unname(n_a), n_b = unname(n_b), intersection_n = shared, union_n = unname(total),
      jaccard = unname(jaccard), overlap_coef = unname(overlap), edge = unname(edge)))
    out$pair_genes <- cbind(scope, data.frame(set_a = ids[a[sorted]], set_b = ids[b[sorted]],
      gene = gene[sorted]))
    left <- a[first]
    right <- b[first]
    isolated[c(left[edge], right[edge])] <- FALSE
  }
  # Preserve the legacy zero-threshold behavior at the default absolute gate.
  # Zero-intersection pairs have no rows in pairs or pair_genes.
  include_zero <- params$min_similarity == 0 && params$min_intersection == 1L
  if (include_zero && sum(has_le) > 1L) isolated[has_le] <- FALSE
  active <- which(!isolated)
  if (length(active) >= 2L) {
    # The threshold defines isolation, not the remaining similarity values.
    # Keep raw distances even for sub-threshold positive pairs among active sets.
    n_active <- length(active)
    ix <- match(left, active)
    iy <- match(right, active)
    keep <- which(!is.na(ix) & !is.na(iy) & shared >= params$min_intersection)
    at <- (ix[keep] - 1) * n_active - ix[keep] * (ix[keep] - 1) / 2 + iy[keep] - ix[keep]
    distances <- rep(1, choose(n_active, 2))
    distances[at] <- 1 - similarity[keep]
    attr(distances, "Size") <- n_active
    class(distances) <- "dist"
    tree <- stats::hclust(distances, method = params$linkage)
    # Centroid and median may invert heights. Use the smallest monotone
    # envelope so a merge cannot occur below an already executed merge.
    tree$height <- cummax(tree$height)
    partition[active] <- n + stats::cutree(tree, h = params$cut_height)
  }
  modules <- split(seq_len(n), partition)
  smallest <- vapply(modules, function(i) ids[i[[1L]]], character(1L))
  modules <- modules[lisa_evidence_order(-lengths(modules), smallest)]
  names(modules) <- sprintf("M%04d", seq_along(modules))
  ordered <- unlist(modules, use.names = FALSE)
  out$modules <- cbind(scope, data.frame(module_id = rep(names(modules), lengths(modules)),
    set_id = ids[ordered], module_size = rep(unname(lengths(modules)), lengths(modules)),
    isolated = isolated[ordered]))
  metric <- if (params$similarity == "jaccard") "jaccard" else "overlap_coef"
  out$module_labels <- lisa_gene_contacts_module_labels(out$modules, out$pairs, set_names, metric)
  out$layout <- lisa_gene_contacts_layout(out$modules, left, right, similarity, partition)
  out$scopes$n_pairs_nonzero <- nrow(out$pairs)
  out$scopes$n_edges <- if (include_zero) choose(sum(has_le), 2) else sum(out$pairs$edge)
  out$scopes$n_modules <- length(modules)
  out$scopes$n_isolated <- sum(isolated)

  support <- lapply(modules, function(i) {
    genes <- as.character(unlist(measured[i], use.names = FALSE))
    symbols <- lisa_gene_contacts_ids(genes)
    n_sets <- tabulate(match(genes, symbols), length(symbols))
    fraction <- n_sets / length(i)
    stats <- lisa_gene_contacts_stat_columns(symbols, statistics)
    data.frame(gene = symbols, n_sets_with_gene = n_sets,
      n_sets_measurable = rep(length(i), length(symbols)), fraction = fraction,
      is_core = fraction >= params$core_fraction, singleton = rep(length(i) == 1L, length(symbols)), stats)
  })
  core <- do.call(rbind, unname(support))
  out$core <- cbind(scope[rep(1L, nrow(core)), , drop = FALSE],
    data.frame(module_id = rep(names(modules), vapply(support, nrow, integer(1L)))), core)
  rownames(out$core) <- NULL
  if (type == "supercategory") {
    children <- assign[assign$supercategory_id %in% id, c("set_id", "category_id")]
    counts <- lapply(modules, function(i) {
      child_ids <- children$category_id[children$set_id %in% ids[i]]
      labels <- lisa_gene_contacts_ids(child_ids)
      data.frame(category_id = labels, n_sets = tabulate(match(child_ids, labels), length(labels)))
    })
    out$module_categories <- cbind(scope,
      data.frame(module_id = rep(names(modules), vapply(counts, nrow, integer(1L)))),
      do.call(rbind, unname(counts)))
  }
  out
}

lisa_gene_contacts_stat_columns <- function(genes, statistics) {
  idx <- match(genes, statistics$gene)
  source <- lisa_gene_evidence_col(statistics, "stat_source")[idx]
  data.frame(gene_stat = as.numeric(statistics$gene_stat[idx]),
    gene_rank = lisa_contact_de_column(statistics, "gene_rank")[idx],
    stat_source = ifelse(is.na(idx) | !is.finite(statistics$gene_stat[idx]) |
      is.na(source), "unavailable", source),
    log2FC = lisa_contact_de_column(statistics, "log2FC")[idx],
    padj = lisa_contact_de_column(statistics, "padj")[idx])
}

lisa_gene_contacts_index <- function(direction, edges, assign, core, cell_genes, statistics) {
  if (!nrow(edges)) return(lisa_gene_contacts_tables()$genes)
  genes <- lisa_gene_contacts_ids(edges$gene)
  assigned <- merge(edges[c("set_id", "gene")], assign, by = "set_id", sort = FALSE)
  category <- unique(assigned[c("gene", "category_id")])
  parent <- unique(assigned[!is.na(assigned$supercategory_id) & nzchar(assigned$supercategory_id),
    c("gene", "supercategory_id")])
  category <- lisa_gene_evidence_sort(category, c("gene", "category_id"))
  labels <- vapply(split(category$category_id, category$gene), paste, character(1L), collapse = ";")
  count <- function(x) tabulate(match(x, genes), length(genes))
  stat <- lisa_gene_contacts_stat_columns(genes, statistics)
  in_category <- core$scope_type == "category"
  in_supercategory <- core$scope_type == "supercategory"
  data.frame(direction = direction, gene = genes, stat,
    n_sets_le = count(edges$gene), n_categories = count(category$gene),
    n_supercategories = count(parent$gene), n_modules_category = count(core$gene[in_category]),
    n_modules_core_category = count(core$gene[in_category & core$is_core]),
    n_modules_supercategory = count(core$gene[in_supercategory]),
    n_modules_core_supercategory = count(core$gene[in_supercategory & core$is_core]),
    n_cells_between = count(cell_genes$gene[cell_genes$view == "all" & cell_genes$class == "between_sets"]),
    categories = unname(labels[genes]))
}
