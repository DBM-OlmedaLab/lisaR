# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

lisa_gene_contacts_cells <- function(view, direction, selected, dictionary_order, by_category,
    measured, modules, core, params) {
  out <- lisa_gene_contacts_tables()[c("cells", "cell_genes", "witness", "order")]
  if (!length(selected)) return(out)
  category_modules <- split(modules[which(modules$scope_type == "category"), , drop = FALSE],
    modules$scope_id[which(modules$scope_type == "category")])
  is_category_core <- which(core$scope_type == "category" & core$is_core)
  if (!params$core_singletons) is_category_core <- is_category_core[!core$singleton[is_category_core]]
  category_core <- split(core[is_category_core, , drop = FALSE], core$scope_id[is_category_core])
  basal_support <- logical(length(selected))
  incidences <- lapply(seq_along(selected), function(i) {
    id <- selected[[i]]
    le <- measured[intersect(names(measured), by_category[[id]])]
    basal_support[[i]] <<- length(le) > 0L
    if (view == "core" && length(le)) {
      m <- category_modules[[id]]
      k <- category_core[[id]]
      core_by_module <- split(as.character(k$gene), as.character(k$module_id))
      module_by_set <- stats::setNames(m$module_id, m$set_id)
      le <- Map(intersect, le, unname(core_by_module[module_by_set[names(le)]]))
    }
    gene <- as.character(unlist(le, use.names = FALSE))
    data.frame(gene = gene, set_id = rep(names(le), lengths(le)))
  })
  # Indexed sets of genes for metrics; incidence rows retained separately
  # so that both sides can be audited without Cartesian-product witnesses.
  presence <- lapply(incidences, function(x) lisa_gene_contacts_ids(x$gene))
  n <- length(selected)
  chunks <- vector("list", n * (n + 1L) / 2)
  item <- 0L
  for (i in seq_len(n)) {
    for (j in seq.int(i, n)) {
      item <- item + 1L
      key <- data.frame(view = view, direction = direction, category_a = selected[[i]], category_b = selected[[j]])
      a <- presence[[i]]
      b <- presence[[j]]
      diagonal <- i == j
      if (diagonal || !length(a) || !length(b)) {
        missing <- c(i, j)[c(!length(a), !length(b))]
        reason <- if (diagonal) "diagonal" else paste(
          paste0(c("a", "b")[c(!length(a), !length(b))], ":",
            ifelse(basal_support[missing], "no_core_genes", "no_measurable_sets")), collapse = ";")
        chunks[[item]] <- list(cells = cbind(key, data.frame(
          status = if (diagonal) "diagonal" else "not_evaluable", na_reason = reason,
          genes_a_n = length(a), genes_b_n = length(b), intersection_n = NA_integer_,
          union_n = NA_integer_, jaccard = NA_real_, n_between_sets = NA_integer_,
          n_multiassign_only = NA_integer_, between_share = NA_real_)))
        next
      }
      shared <- intersect(a, b)
      union_n <- length(a) + length(b) - length(shared)
      jaccard <- length(shared) / union_n
      n_between <- 0L
      detail <- witness <- NULL
      if (length(shared)) {
        left <- incidences[[i]]
        right <- incidences[[j]]
        left <- left[left$gene %in% shared, , drop = FALSE]
        right <- right[right$gene %in% shared, , drop = FALSE]
        identical_witness <- merge(left, right, by = c("gene", "set_id"), sort = FALSE)$gene
        a_idx <- match(left$gene, shared)
        b_idx <- match(right$gene, shared)
        between <- tabulate(a_idx, length(shared)) > 1L | tabulate(b_idx, length(shared)) > 1L |
          left$set_id[match(shared, left$gene)] != right$set_id[match(shared, right$gene)]
        n_between <- sum(between)
        detail <- cbind(key, data.frame(gene = shared, class = ifelse(between, "between_sets", "multiassign_only"),
          has_identical_set_witness = shared %in% identical_witness))
        witness <- cbind(key, lisa_gene_evidence_sort(rbind(
          transform(left, side = "a"), transform(right, side = "b")),
          c("gene", "side", "set_id"))[c("gene", "side", "set_id")])
      }
      chunks[[item]] <- list(cells = cbind(key, data.frame(status = "evaluated", na_reason = "",
        genes_a_n = length(a), genes_b_n = length(b), intersection_n = length(shared),
        union_n = union_n, jaccard = jaccard, n_between_sets = n_between,
        n_multiassign_only = length(shared) - n_between, between_share = n_between / union_n)), cell_genes = detail, witness = witness)
    }
  }
  for (name in c("cells", "cell_genes", "witness")) {
    rows <- do.call(rbind, lapply(chunks, "[[", name))
    if (!is.null(rows)) out[[name]] <- rows
  }
  ordered <- lisa_contact_similarity_order(out$cells, selected, params$linkage)
  out$order <- rbind(
    data.frame(view = view, direction = direction, order_type = "similarity",
      category_id = ordered, position = seq_len(n)),
    data.frame(view = view, direction = direction, order_type = "supercategory",
      category_id = intersect(dictionary_order, selected), position = seq_len(n)))
  out
}

#' Order measurable categories by distinct-set share
#' @noRd
lisa_contact_similarity_order <- function(cells, selected, linkage) {
  evaluated <- cells[cells$status == "evaluated", ]
  # Diagonal counts also identify supported categories when there is no pair.
  supported <- cells$category_a[cells$status == "diagonal" & cells$genes_a_n > 0L]
  ids <- intersect(selected, supported)
  if (length(ids) > 1L) {
    distances <- matrix(0, length(ids), length(ids))
    a <- match(evaluated$category_a, ids)
    b <- match(evaluated$category_b, ids)
    distances[cbind(a, b)] <- distances[cbind(b, a)] <- 1 - evaluated$between_share
    ids <- ids[stats::hclust(stats::as.dist(distances), method = linkage)$order]
  }
  c(ids, setdiff(selected, supported))
}

#' Restore the distinct-set measure and leaf order in pre-S4a saved tables
#' @noRd
lisa_contact_restore_matrix <- function(tables) {
  if ("between_share" %in% names(tables$cells)) return(tables)
  cells <- tables$cells
  cells$between_share <- rep(NA_real_, nrow(cells))
  valid <- which(cells$status == "evaluated" & cells$union_n > 0L)
  cells$between_share[valid] <- cells$n_between_sets[valid] / cells$union_n[valid]
  ord <- tables$order
  linkage <- tables$meta$value[match("linkage", tables$meta$key)]
  for (direction in unique(ord$direction)) {
    for (view in unique(ord$view)) {
      rows <- which(ord$order_type == "similarity" & ord$direction == direction & ord$view == view)
      subset <- cells[cells$direction == direction & cells$view == view, ]
      ids <- lisa_gene_contacts_ids(ord$category_id[rows])
      ord$position[rows] <- match(ord$category_id[rows], lisa_contact_similarity_order(subset, ids, linkage))
    }
  }
  tables$cells <- cells
  tables$order <- ord
  tables
}
