# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Validate the gene-contact configuration
#' @noRd
lisa_gene_contacts_params <- function(similarity = "jaccard", min_similarity = .35,
    linkage = "average", cut_height = .65, core_fraction = .5,
    categories = "significant", seed = 23L, min_intersection = 1L,
    core_singletons = TRUE, gene_order = "recurrence") {
  choices <- list(gene_order = c("recurrence", "specificity"), similarity = c("jaccard", "overlap"), categories = c("significant", "all"),
    linkage = c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid"))
  values <- list(similarity = similarity, min_similarity = min_similarity,
    linkage = linkage, cut_height = cut_height, core_fraction = core_fraction,
    categories = categories, seed = seed, min_intersection = min_intersection,
    core_singletons = core_singletons, gene_order = gene_order)
  for (name in names(choices)) {
    value <- values[[name]]
    if (!is.character(value) || length(value) != 1L || !value %in% choices[[name]])
      stop("LISA-CONTACT-001 invalid ", name, ".", call. = FALSE)
  }
  for (name in c("min_similarity", "cut_height", "core_fraction")) {
    value <- values[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 1)
      stop("LISA-CONTACT-001 ", name, " must be a finite number in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
    stop("LISA-CONTACT-001 seed must be a nonnegative integer.", call. = FALSE)
  if (!is.numeric(min_intersection) || length(min_intersection) != 1L ||
      !is.finite(min_intersection) || min_intersection < 1 ||
      min_intersection > .Machine$integer.max || min_intersection != floor(min_intersection))
    stop("LISA-CONTACT-001 min_intersection must be a positive integer.", call. = FALSE)
  if (!is.logical(core_singletons) || length(core_singletons) != 1L || is.na(core_singletons))
    stop("LISA-CONTACT-001 core_singletons must be TRUE or FALSE.", call. = FALSE)
  values$min_intersection <- as.integer(min_intersection)
  values$seed <- as.integer(seed)
  values
}

# Typed prototypes also define headers on empty and non-evaluable units.
lisa_gene_contacts_tables <- function() {
  scope <- data.frame(scope_type = character(), scope_id = character(), direction = character())
  pair <- cbind(scope, data.frame(set_a = character(), set_b = character()))
  module <- cbind(scope, data.frame(module_id = character()))
  cell <- data.frame(view = character(), direction = character(),
    category_a = character(), category_b = character())
  shared <- cbind(cell, data.frame(gene = character()))
  list(meta = data.frame(key = character(), value = character()),
    sets = data.frame(set_id = character(), set_name = character(), direction = character(),
      nes = numeric(), padj = numeric(), set_size = integer(), le_n = integer(),
      le_status = character(), eligible = logical(), exclusion_reason = character()),
    assign = data.frame(set_id = character(), category_id = character(), category_name = character(),
      supercategory_id = character(), supercategory_name = character()),
    leading_edges = data.frame(direction = character(), set_id = character(), gene = character()),
    scopes = cbind(scope, data.frame(n_sets = integer(), n_measurable = integer(),
      n_pairs_total = numeric(), n_pairs_nonzero = integer(), n_edges = integer(),
      n_modules = integer(), n_isolated = integer())),
    pairs = cbind(pair, data.frame(n_a = integer(), n_b = integer(),
      intersection_n = integer(), union_n = integer(), jaccard = numeric(),
      overlap_coef = numeric(), edge = logical())),
    pair_genes = cbind(pair, data.frame(gene = character())),
    modules = cbind(module, data.frame(set_id = character(), module_size = integer(), isolated = logical())),
    module_labels = cbind(module, data.frame(n_sets = integer(), medoid_set_id = character(),
      label = character(), keywords = character())),
    layout = cbind(scope, data.frame(set_id = character(), module_id = character(), x = numeric(), y = numeric())),
    module_categories = cbind(module, data.frame(category_id = character(), n_sets = integer())),
    core = cbind(module, data.frame(gene = character(), n_sets_with_gene = integer(),
      n_sets_measurable = integer(), fraction = numeric(), is_core = logical(),
      singleton = logical(), gene_stat = numeric(), gene_rank = numeric(), stat_source = character(),
      log2FC = numeric(), padj = numeric())),
    cells = cbind(cell, data.frame(status = character(), na_reason = character(),
      genes_a_n = integer(), genes_b_n = integer(), intersection_n = integer(),
      union_n = integer(), jaccard = numeric(), n_between_sets = integer(), n_multiassign_only = integer(),
      between_share = numeric())),
    cell_genes = cbind(shared, data.frame(class = character(), has_identical_set_witness = logical())),
    witness = cbind(shared, data.frame(side = character(), set_id = character())),
    order = data.frame(view = character(), direction = character(), order_type = character(),
      category_id = character(), position = integer()),
    genes = data.frame(direction = character(), gene = character(), gene_stat = numeric(),
      gene_rank = numeric(), stat_source = character(), log2FC = numeric(), padj = numeric(),
      n_sets_le = integer(), n_categories = integer(),
      n_supercategories = integer(), n_modules_category = integer(), n_modules_core_category = integer(),
      n_modules_supercategory = integer(), n_modules_core_supercategory = integer(),
      n_cells_between = integer(), categories = character(), n_sets_member = integer(),
      observed_le = integer(), expected_le = numeric(), specificity = numeric(), membership_source = character()),
    gene_category_specificity = data.frame(gene = character(), category_id = character(),
      direction = character(), n_sets_member = integer(), n_sets_le = integer(),
      expected_le = numeric(), specificity = numeric(), membership_source = character()))
}

lisa_gene_contacts_ids <- function(x) sort(unique(x[!is.na(x) & nzchar(x)]), method = "radix")

#' Compute leading-edge overlaps for one analysis, collection and tier
#'
#' The read adapter defines the input contract: sets carry a list column
#' leading_edge, assign maps sets to categories, and statistics maps exact
#' gene symbols to standardized DE measurements and rank provenance. No RNG is consumed.
#' @noRd
lisa_gene_contacts_compute <- function(inputs, params = lisa_gene_contacts_params()) {
  params <- do.call(lisa_gene_contacts_params, params)
  tables <- lisa_gene_contacts_tables()
  cutoff <- lisa_validate_gsea_padj_cutoff(inputs$gsea_padj_cutoff)
  sets <- lisa_gene_evidence_sort(inputs$sets, "set_id")
  assign <- lisa_gene_evidence_sort(unique(inputs$assign[names(tables$assign)]), names(tables$assign))
  assign <- assign[assign$category_id %in% setdiff(lisa_gene_contacts_ids(assign$category_id),
    "OTHER_UNCLASSIFIED"), , drop = FALSE]
  categories <- unique(assign[setdiff(names(assign), "set_id")])
  if (length(lisa_gene_contacts_ids(sets$set_id)) != nrow(sets) || anyDuplicated(categories$category_id) ||
      length(setdiff(assign$set_id, sets$set_id)))
    stop("LISA-CONTACT-002 set IDs must be unique and category assignments consistent.", call. = FALSE)
  statistics <- unique(inputs$statistics)
  if (anyDuplicated(statistics$gene))
    stop("LISA-CONTACT-002 ambiguous gene statistic.", call. = FALSE)

  le <- stats::setNames(lapply(sets$leading_edge, lisa_evidence_genes), sets$set_id)
  sets$le_n <- lengths(le)
  if (any(!sets$le_status %in% c("recorded", "empty", "not_recorded")) ||
      any((sets$le_n > 0L) != (sets$le_status == "recorded")))
    stop("LISA-CONTACT-002 leading-edge status conflicts with its genes.", call. = FALSE)
  sets$direction <- rep(NA_character_, nrow(sets))
  sets$direction[which(is.finite(sets$nes) & sets$nes > 0)] <- "positive"
  sets$direction[which(is.finite(sets$nes) & sets$nes < 0)] <- "negative"
  sets$exclusion_reason <- rep("", nrow(sets))
  sets$exclusion_reason[which(sets$padj > cutoff)] <- "not_significant"
  sets$exclusion_reason[which(sets$nes == 0)] <- "zero_nes"
  sets$exclusion_reason[!is.finite(sets$nes) | !is.finite(sets$padj) |
    sets$padj < 0 | sets$padj > 1 | sets$eligible_for_gsea %in% FALSE] <- "gsea_not_evaluable"
  sets$exclusion_reason[!sets$set_id %in% assign$set_id] <- "unmapped"
  sets$eligible <- sets$exclusion_reason == ""
  tables$sets <- sets[names(tables$sets)]
  tables$assign <- assign

  selected <- lisa_gene_contacts_ids(categories$category_id)
  inference_status <- if (is.null(inputs$inference)) "unavailable" else "available"
  if (params$categories == "significant" && is.null(inputs$inference)) {
    selected <- character()
  } else if (params$categories == "significant") {
    inference <- inputs$inference
    passes <- inference$status %in% "significant" & is.finite(inference$category_p_adjusted) &
      is.finite(inference$alpha) & inference$category_p_adjusted <= inference$alpha
    selected <- intersect(selected, inference$category_id[passes])
  }
  status <- if (params$categories == "significant" && is.null(inputs$inference)) "not_evaluable" else
    if (!length(selected)) "no_selected_categories" else "available"
  membership <- inputs$membership
  membership_source <- if (is.null(membership)) "unavailable" else
    if (is.null(inputs$membership_source)) "provided_ranked_membership" else inputs$membership_source
  meta <- c(list(schema_version = 1L), inputs$provenance,
    list(analysis_id = inputs$analysis_id, collection = inputs$collection, tier = inputs$tier,
      gsea_padj_cutoff = cutoff), params,
    list(defaults_provisional = TRUE, inference_status = inference_status,
      statistic_status = if (any(is.finite(statistics$gene_stat))) "available" else "unavailable",
      padj_status = if (any(is.finite(lisa_contact_de_column(statistics, "padj")))) "available" else "unavailable",
      contacts_status = status, n_categories_selected = length(selected),
      module_categories_counts = "non-additive under multi-assignment",
      module_id_scope = "scope_type / scope_id / direction",
      membership_source = membership_source,
      gene_specificity = "(observed_le + 0.5) / (expected_le + 0.5); expected_le sums le_n/member_n",
      gene_specificity_universe = "eligible measurable sets only; gene rows have observed leading-edge support",
      core_singletons_scope = "core contact incidences only; modules and core table retained",
      gene_index_n_cells_between = "all view only",
      cell_order_similarity = "distinct-set share; supported block first, missing evidence appended",
      module_clustering = "raw 1 - similarity on nonisolated nodes; monotone envelope for height inversions"))
  tables$meta <- data.frame(key = names(meta), value = vapply(meta, as.character, character(1)))

  by_category <- split(assign$set_id, assign$category_id)
  has_parent <- !is.na(assign$supercategory_id) & nzchar(assign$supercategory_id)
  by_parent <- split(assign$set_id[has_parent], assign$supercategory_id[has_parent])
  catalog <- lisa_gene_evidence_sort(categories, "category_id")
  ord <- inputs$category_order
  ord <- as.numeric(ord[match(catalog$category_id, names(ord))])
  if (!length(ord)) ord <- rep(NA_real_, nrow(catalog))
  dictionary_order <- catalog$category_id[lisa_evidence_order(
    is.na(catalog$supercategory_id) | !nzchar(catalog$supercategory_id), ord,
    catalog$supercategory_id, catalog$category_id)]
  # Gather scope/direction chunks before binding, rather than repeatedly
  # copying growing witness tables.
  chunks <- list()
  set_names <- stats::setNames(sets$set_name, sets$set_id)
  scope_tables <- c("scopes", "pairs", "pair_genes", "modules", "module_labels",
    "layout", "module_categories", "core")
  for (direction in c("negative", "positive")) {
    eligible <- sets$set_id[sets$eligible & sets$direction %in% direction]
    measured <- le[intersect(eligible, names(le)[lengths(le) > 0L])]
    runs <- list()
    for (type in c("category", "supercategory")) {
      groups <- if (type == "category") by_category else by_parent
      for (id in lisa_gene_contacts_ids(names(groups))) {
        members <- intersect(eligible, groups[[id]])
        runs[[length(runs) + 1L]] <- lisa_gene_contacts_scope(type, id, direction,
          members, measured[intersect(members, names(measured))], assign, statistics, params, set_names)
      }
    }
    by_scope <- lapply(scope_tables,
      function(name) do.call(rbind, lapply(runs, "[[", name)))
    names(by_scope) <- scope_tables

    contacts <- lapply(c("all", "core"), function(view) {
      lisa_gene_contacts_cells(view, direction, selected, dictionary_order, by_category,
        measured, by_scope$modules, by_scope$core, params)
    })
    by_cell <- lapply(c("cells", "cell_genes", "witness", "order"),
      function(name) do.call(rbind, lapply(contacts, "[[", name)))
    names(by_cell) <- c("cells", "cell_genes", "witness", "order")
    flat <- unlist(measured, use.names = FALSE)
    edges <- data.frame(direction = rep(direction, length(flat)), set_id = rep(as.character(names(measured)), lengths(measured)),
      gene = as.character(flat))
    index <- lisa_gene_contacts_index(direction, edges, assign, by_scope$core, by_cell$cell_genes, statistics)
    specificity <- lisa_gene_contacts_specificity(index$gene, index$n_sets_le,
      measured, membership, membership_source)
    index[names(specificity)[-1L]] <- specificity[-1L]
    category_specificity <- lapply(names(by_category), function(id) {
      local <- measured[intersect(names(measured), by_category[[id]])]
      if (!length(local)) return(NULL)
      counts <- table(unlist(local, use.names = FALSE))
      genes <- lisa_gene_contacts_ids(names(counts))
      x <- lisa_gene_contacts_specificity(genes, as.integer(counts[genes]), local,
        membership, membership_source)
      x$n_sets_le <- x$observed_le
      x$category_id <- id
      x$direction <- direction
      x[names(tables$gene_category_specificity)]
    })
    chunks[[direction]] <- c(by_scope, by_cell, list(leading_edges = edges, genes = index,
      gene_category_specificity = do.call(rbind, category_specificity)))
  }
  for (name in names(chunks[[1L]])) {
    rows <- do.call(rbind, lapply(chunks, "[[", name))
    if (!is.null(rows) && nrow(rows) > 0L) tables[[name]] <- rows
  }
  for (name in setdiff(names(tables), "meta")) rownames(tables[[name]]) <- NULL
  attr(tables, "run_dir") <- inputs$run_dir
  tables
}
