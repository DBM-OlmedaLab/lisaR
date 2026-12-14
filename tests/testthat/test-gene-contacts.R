contact_input <- function() {
  edges <- list(A = c("a", "a2", "u"), B = c("a", "a2", "bridge", "u"),
    C = c("b", "b2", "bridge", "u"), D = c("b", "b2", "u"),
    M = c("multi", "mixed"), T = c("mixed"), I = "isolated",
    N = "u", X = character(), Y = character(), Z = "excluded")
  sets <- data.frame(set_id = names(edges), set_name = names(edges), nes = 1, padj = .01,
    set_size = lengths(edges), eligible_for_gsea = TRUE, le_status = "recorded")
  sets$nes[sets$set_id == "N"] <- -1
  sets$padj[sets$set_id == "Z"] <- .20
  sets$le_status[sets$set_id == "X"] <- "not_recorded"
  sets$le_status[sets$set_id == "Y"] <- "empty"
  sets$leading_edge <- unname(edges)
  assign <- data.frame(set_id = c("A", "B", "C", "D", "M", "M", "T", "I", "N", "X", "Y", "Z"),
    category_id = c("A_side", "A_side", "B_side", "B_side", "Left", "Right", "Right",
      "Solo", "A_side", "Missing", "Missing", "Missing"))
  assign$category_name <- assign$category_id
  assign$supercategory_id <- ifelse(assign$category_id == "Solo", "", "Parent")
  assign$supercategory_name <- assign$supercategory_id
  inference <- unique(data.frame(category_id = assign$category_id, status = "significant",
    category_p_adjusted = .01, alpha = .05))
  list(analysis_id = "analysis", collection = "collection", tier = "core",
    gsea_padj_cutoff = .05, sets = sets, assign = assign, inference = inference,
    statistics = data.frame(gene = "bridge", gene_stat = -6, gene_rank = 19, stat_source = "test"))
}

test_that("contact parameters validate every parameter domain", {
  params <- lisa_gene_contacts_params()
  expect_identical(params$similarity, "jaccard")
  expect_identical(params$seed, 23L)
  expect_error(lisa_gene_contacts_params(similarity = "cosine"), "similarity")
  expect_error(lisa_gene_contacts_params(min_similarity = -1), "min_similarity")
  expect_error(lisa_gene_contacts_params(linkage = NA), "linkage")
  expect_error(lisa_gene_contacts_params(cut_height = Inf), "cut_height")
  expect_error(lisa_gene_contacts_params(core_fraction = c(.5, .75)), "core_fraction")
  expect_error(lisa_gene_contacts_params(categories = "yes"), "categories")
  expect_error(lisa_gene_contacts_params(seed = 12.5), "seed")
})

test_that("contacts and modules match the hand-built oracle", {
  d <- contact_input()
  x <- lisa_gene_contacts_compute(d)
  pair <- subset(x$pairs, scope_type == "supercategory" & set_a == "B" & set_b == "C")
  expect_equal(pair$intersection_n, 2)
  expect_equal(pair$n_a, 4)
  expect_equal(pair$n_b, 4)
  expect_equal(pair$union_n, 6)
  expect_equal(pair$jaccard, 1/3)
  expect_equal(pair$overlap_coef, 1/2)
  expect_false(pair$edge)
  alternate <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(similarity = "overlap"))
  expect_true(subset(alternate$pairs, scope_type == "supercategory" & set_a == "B" & set_b == "C")$edge)
  modules <- subset(x$modules, scope_id == "Parent" & direction == "positive")
  expect_identical(modules$set_id, c("A", "B", "C", "D", "M", "T"))
  expect_identical(modules$module_id, rep(c("M0001", "M0002", "M0003"), each = 2L))
  expect_equal(subset(x$scopes, scope_id == "Parent" & direction == "positive")$n_pairs_total, 15)
  expect_equal(sum(subset(x$module_categories, module_id == "M0003")$n_sets), 3)
  expect_true(subset(x$modules, set_id == "I")$isolated)
  expect_false(any(c("X", "Y", "Z") %in% x$modules$set_id))
  expect_identical(subset(x$sets, set_id %in% c("X", "Y", "Z"))$le_status, c("not_recorded", "empty", "recorded"))
  expect_identical(subset(x$sets, set_id == "Z")$exclusion_reason, "not_significant")
  expect_false(any(x$modules$scope_type == "supercategory" & x$modules$set_id == "I"))
  observed <- subset(x$core, gene == "bridge")
  expect_true(all(observed$gene_rank == 19 & observed$gene_stat == -6))
  expect_true(all(observed$fraction == .5))
  expect_true(all(subset(x$core, gene == "isolated")$singleton))
  expect_true(all(subset(x$core, gene == "u")$fraction == 1))

  cell <- subset(x$cells, view == "all" & direction == "positive" &
    category_a == "A_side" & category_b == "B_side")
  expect_equal(unlist(cell[c("genes_a_n", "genes_b_n", "intersection_n", "union_n", "jaccard",
    "n_between_sets", "n_multiassign_only")], use.names = FALSE), c(4, 4, 2, 6, 1/3, 2, 0))
  genes <- subset(x$cell_genes, view == "all" & direction == "positive" &
    category_a == "Left" & category_b == "Right")
  expect_identical(genes$gene, c("mixed", "multi"))
  expect_identical(genes$class, c("between_sets", "multiassign_only"))
  expect_identical(genes$has_identical_set_witness, c(TRUE, TRUE))
  expect_equal(subset(x$cells, view == "all" & direction == "positive" &
    category_a == "A_side" & category_b == "Left")$intersection_n, 0)
  expect_true(all(is.na(subset(x$cells, status == "diagonal")$jaccard)))
  expect_identical(subset(x$cells, view == "all" & direction == "negative" &
    category_a == "A_side" & category_b == "B_side")$na_reason, "b:no_measurable_sets")
  expect_equal(subset(x$genes, gene == "u" & direction == "negative")$n_sets_le, 1)
  stricter <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(core_fraction = 1))
  expect_identical(subset(stricter$cell_genes, view == "core" & direction == "positive" &
    category_a == "A_side" & category_b == "B_side")$gene, "u")
})

test_that("distinct-set share preserves zero and missing states and drives leaf order", {
  x <- lisa_gene_contacts_compute(contact_input())
  cells <- x$cells
  ok <- cells$status == "evaluated"
  expect_true(all(is.na(cells$between_share[!ok])))
  expect_true(any(cells$between_share[ok] == 0))
  expect_equal(cells$between_share[ok], cells$n_between_sets[ok] / cells$union_n[ok])
  contact <- subset(cells, direction == "positive" & view == "all" &
    category_a == "Left" & category_b == "Right")
  expect_equal(contact$between_share, .5)
  expect_equal(contact$jaccard, 1)
  ids <- LETTERS[1:4]
  synthetic <- expand.grid(category_a = ids, category_b = ids, stringsAsFactors = FALSE)
  synthetic <- subset(synthetic, category_a <= category_b)
  synthetic$status <- ifelse(synthetic$category_a == synthetic$category_b, "diagonal", "evaluated")
  synthetic$genes_a_n <- 10L
  keys <- paste0(synthetic$category_a, synthetic$category_b)
  synthetic$between_share <- ifelse(keys %in% c("AC", "BD"), .8, 0)
  synthetic$jaccard <- ifelse(keys %in% c("AB", "CD"), .99, synthetic$between_share)
  share_order <- lisa_contact_similarity_order(synthetic, ids, "average")
  expect_setequal(share_order[1:2], c("A", "C"))
  expect_setequal(share_order[3:4], c("B", "D"))
  synthetic$between_share <- synthetic$jaccard
  expect_false(identical(share_order, lisa_contact_similarity_order(synthetic, ids, "average")))

  legacy <- x[c("cells", "order", "meta")]
  legacy$cells$between_share <- NULL
  legacy$order$position[legacy$order$order_type == "similarity"] <- 0L
  restored <- lisa_contact_restore_matrix(legacy)
  expect_identical(restored$cells, x$cells)
  expect_identical(restored$order, x$order)
})

test_that("row order, tied clustering and redundant assignments do not change contacts", {
  d <- contact_input()
  x <- lisa_gene_contacts_compute(d)
  d$sets <- d$sets[rev(seq_len(nrow(d$sets))), ]
  d$sets$leading_edge <- lapply(d$sets$leading_edge, rev)
  d$assign <- rbind(d$assign[rev(seq_len(nrow(d$assign))), ], d$assign[1:4, ])
  d$inference <- d$inference[rev(seq_len(nrow(d$inference))), ]
  expect_identical(lisa_gene_contacts_compute(d), x)
  expect_true(all(x$cells$category_a <= x$cells$category_b))
  expect_false(anyDuplicated(x$cells[c("view", "direction", "category_a", "category_b")]) > 0)
  # Reconstruct the symmetric full matrix from the canonical triangle.
  cells <- subset(x$cells, view == "all" & direction == "positive")
  ids <- unique(cells$category_a)
  mat <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  mat[cbind(cells$category_a, cells$category_b)] <- cells$jaccard
  mat[cbind(cells$category_b, cells$category_a)] <- cells$jaccard
  expect_identical(mat, t(mat))
  expect_setequal(subset(x$order, view == "all" & direction == "positive" &
    order_type == "similarity")$category_id, ids)
})

test_that("normalized witnesses and leading edges reproduce pair, cell and index counts", {
  x <- lisa_gene_contacts_compute(contact_input())
  pair_key <- c("scope_type", "scope_id", "direction", "set_a", "set_b")
  pcs <- stats::aggregate(list(shared = x$pair_genes$gene), x$pair_genes[pair_key], length)
  pairs <- merge(pcs, x$pairs, by = pair_key)
  expect_equal(nrow(pairs), nrow(x$pairs))
  expect_equal(pairs$shared, pairs$intersection_n)
  expect_equal(pairs$jaccard, pairs$shared / (pairs$n_a + pairs$n_b - pairs$shared))

  cell_key <- c("view", "direction", "category_a", "category_b", "gene")
  w <- reshape(unique(x$witness[c(cell_key, "side")]), idvar = cell_key, timevar = "side",
    direction = "wide")
  expect_equal(nrow(w), nrow(x$cell_genes))
  for (i in seq_len(nrow(x$cell_genes))) {
    g <- x$cell_genes[i, ]
    witnesses <- merge(g[cell_key], x$witness, by = cell_key)
    a <- witnesses$set_id[witnesses$side == "a"]
    b <- witnesses$set_id[witnesses$side == "b"]
    expect_true(length(a) > 0L && length(b) > 0L)
    expect_identical(g$has_identical_set_witness, length(intersect(a, b)) > 0L)
    expect_identical(g$class, if (any(outer(a, b, "!="))) "between_sets" else "multiassign_only")
  }
  cell_genes <- unique(x$witness[cell_key])
  cell_counts <- stats::aggregate(list(shared = cell_genes$gene), cell_genes[head(cell_key, -1)], length)
  counts <- merge(cell_counts, x$cells, by = head(cell_key, -1))
  expect_equal(counts$shared, counts$intersection_n)
  expect_equal(counts$jaccard, counts$shared / (counts$genes_a_n + counts$genes_b_n - counts$shared))
  for (i in seq_len(nrow(x$genes))) {
    row <- x$genes[i, ]
    set_ids <- unique(x$leading_edges$set_id[x$leading_edges$direction == row$direction &
      x$leading_edges$gene == row$gene])
    detail <- subset(x$cell_genes, view == "all" & class == "between_sets" &
      direction == row$direction & gene == row$gene)
    expect_equal(row$n_sets_le, length(set_ids))
    expect_equal(row$n_cells_between, nrow(detail))
  }
})

test_that("unavailable inference does not silently widen selected categories", {
  d <- contact_input()
  d$inference <- NULL
  x <- lisa_gene_contacts_compute(d)
  expect_equal(nrow(x$cells), 0)
  expect_equal(subset(x$meta, key == "contacts_status")$value, "not_evaluable")
  expect_gt(nrow(x$modules), 0)
  expect_gt(nrow(lisa_gene_contacts_compute(d, lisa_gene_contacts_params(categories = "all"))$cells), 0)

  d <- contact_input()
  d$inference$category_p_adjusted[d$inference$category_id == "Left"] <- .051
  d$inference$status[d$inference$category_id == "A_side"] <- "not_significant"
  x <- lisa_gene_contacts_compute(d)
  expect_false(any(c("Left", "A_side") %in% x$order$category_id))
  expect_true(any(x$scopes$scope_id == "A_side"))
  d$assign <- d$assign[FALSE, ]
  d$sets <- d$sets[FALSE, ]
  x <- lisa_gene_contacts_compute(d)
  expect_false(any(vapply(x[-1L], nrow, integer(1L)) > 0L))
  expect_named(x$pair_genes, c("scope_type", "scope_id", "direction", "set_a", "set_b", "gene"))
})

test_that("saved units use pinned assignment snapshots, recorded cutoff and DE provenance", {
  root <- withr::local_tempdir()
  unit <- file.path(root, "outputs/single_de/fixture/collection_GOBP-C2")
  for (dir in c("inputs", "enrichment", "qc", "lisa_tables"))
    dir.create(file.path(unit, dir), recursive = TRUE)
  write <- function(x, target) utils::write.table(x, file.path(unit, target), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "NA")
  gsea_path <- "enrichment/fixture_GSEA_complete_annotated.tsv"
  g <- data.frame(pathway = c("SET_A", "SET_A", "SET_B"), NES = c(1, 1, -2),
    padj = c(.03, .03, .03), size = 20, leadingEdge = c("Y/X", "X/Y", NA),
    category_id = c("visible_label", "visible_label_2", "B"), tier = "core")
  write(g, gsea_path)
  write(data.frame(pathway = c("SET_A", "SET_B", "SET_LEDGER"), eligible_for_gsea = c(TRUE, TRUE, FALSE)),
    "qc/fixture_GSEA_universe_ledger.tsv")
  write(data.frame(comparison = "fixture", lisa_universe = "GOBP-C2", lisa_dictionary = "core", gsea_padj_cutoff = .04),
    "qc/fixture_ranking_qc.tsv")
  write(data.frame(gene_set_id = c("SET_A", "SET_A", "SET_B", "SET_LEDGER", "SET_A"),
    category_id = c("A", "B", "B", "A", "OTHER_UNCLASSIFIED")), "qc/lisa_category_membership.tsv")
  write(data.frame(category_id = c("A", "B"), display_name = c("A label", "B label"),
    macrogroup_id = c("P", ""), macrogroup_name = c("Parent", ""),
    macrogroup_order = c(1, NA)), "qc/lisa_category_palette.tsv")
  write(data.frame(symbol = c("X", "Y"), rank_value = c(3, 2), statistic = c(9, NA)),
    "inputs/fixture_standardized_DE.tsv")
  write(data.frame(standard_column = "rank_value", source_column = "logFC"), "qc/fixture_input_column_mapping.tsv")
  write(data.frame(symbol = c("X", "Y"), rank_value = c(4, 2)), "inputs/fixture_ranked_genes.tsv")

  d <- lisa_gene_contacts_read_unit(root, "fixture", "GOBP-C2", "core")
  expect_null(d$inference)
  expect_identical(d$gsea_padj_cutoff, .04)
  expect_setequal(d$assign$category_id, c("A", "B"))
  expect_setequal(d$assign$category_id[d$assign$set_id == "SET_A"], c("A", "B"))
  expect_equal(d$statistics$gene_stat, c(9, NA))
  expect_equal(d$statistics$gene_rank, c(4, 2))
  expect_true(all(nchar(unlist(d$provenance[grepl("_sha256$", names(d$provenance))])) == 64))
  x <- lisa_gene_contacts_compute(d)
  expect_true(subset(x$sets, set_id == "SET_A")$eligible)
  expect_identical(subset(x$sets, set_id == "SET_B")$le_status, "not_recorded")
  expect_identical(subset(x$sets, set_id == "SET_LEDGER")$exclusion_reason, "gsea_not_evaluable")
  expect_error(lisa_gene_contacts_write(x, file.path(root, "derived")), "outside the source")
  out <- withr::local_tempdir()
  paths <- lisa_gene_contacts_write(x, out)
  expect_true(all(file.exists(paths)))
  expect_equal(readLines(paths[["cells"]]), paste(names(x$cells), collapse = "\t"))
  con <- gzfile(paths[["witness"]], "rt")
  expect_equal(readLines(con), paste(names(x$witness), collapse = "\t"))
  close(con)

  expect_error(lisa_gene_contacts_read_unit(root, "fixture", "GOBP-C2", "expanded"), "requested lisa_dictionary")
  g$NES[2L] <- 3
  write(g, gsea_path)
  expect_error(lisa_gene_contacts_read_unit(root, "fixture", "GOBP-C2", "core"), "conflicting GSEA nes")
})

test_that("zero-similarity edges and an empty module core are explicit", {
  d <- contact_input()
  x <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(min_similarity = 0))
  scope <- subset(x$scopes, scope_id == "Parent" & direction == "positive")
  expect_equal(scope$n_edges, scope$n_pairs_total)
  expect_lt(scope$n_pairs_nonzero, scope$n_pairs_total)
  expect_equal(scope$n_isolated, 0L)

  ai <- d$sets$set_id %in% c("A", "B", "C")
  d$sets$leading_edge[ai] <- list(c("a", "b"), c("b", "c"), c("a", "c"))
  d$assign$category_id[d$assign$set_id == "C"] <- "A_side"
  d$assign$category_name <- d$assign$category_id
  x <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(min_similarity = .3,
    cut_height = .7, core_fraction = 1))
  cells <- subset(x$cells, direction == "positive" & category_a == "A_side" & category_b == "B_side")
  expect_identical(cells$status, c("evaluated", "not_evaluable"))
  expect_identical(cells$na_reason, c("", "a:no_core_genes"))
})

test_that("gene recurrence counts modules separately for each scope", {
  d <- contact_input()
  x <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(core_fraction = .75))
  counts <- function(g, sign) {
    row <- x$genes[x$genes$gene == g & x$genes$direction == sign, ]
    as.integer(unlist(row[c("n_modules_category", "n_modules_core_category",
      "n_modules_supercategory", "n_modules_core_supercategory")]))
  }
  expect_identical(counts("bridge", "positive"), c(2L, 0L, 2L, 0L))
  expect_identical(counts("u", "positive"), c(2L, 2L, 2L, 2L))
  expect_identical(counts("u", "negative"), c(1L, 1L, 1L, 1L))
  expect_identical(counts("multi", "positive"), c(2L, 1L, 1L, 0L))
  expect_identical(counts("isolated", "positive"), c(1L, 1L, 0L, 0L))
})

test_that("layout covers measurable sets and packs modules before isolates", {
  d <- contact_input()
  d$assign$supercategory_id <- "Parent"
  d$assign$supercategory_name <- "Parent"
  x <- lisa_gene_contacts_compute(d)
  expect_identical(x$layout[1:5], x$modules[names(x$layout)[1:5]])
  expect_true(all(is.finite(x$layout$x) & is.finite(x$layout$y)))
  parent <- subset(x$layout, scope_id == "Parent" & direction == "positive")
  expect_equal(parent$x, c(-.32, .32, .68, 1.32, -.32, .32, 0))
  expect_equal(parent$y, c(0, 0, 0, 0, -1, -1, -2))
  d$assign <- d$assign[nrow(d$assign):1, ]
  d$sets <- d$sets[nrow(d$sets):1, ]
  expect_identical(lisa_gene_contacts_compute(d)$layout, x$layout)
  xy <- lisa_gene_contacts_module_xy(3L, c(1L, 1L, 2L), c(2L, 3L, 3L), c(.8, .6, .2))
  expect_true(all(is.finite(xy)))
  expect_equal(nrow(unique(xy)), 3L)
  expect_equal(lisa_gene_contacts_module_xy(3L, c(1L, 1L, 2L), c(2L, 3L, 3L), rep(1, 3)),
    matrix(0, 3, 2))
})

test_that("module medoids use all within-module pairs and the configured metric", {
  modules <- data.frame(scope_type = "category", scope_id = "immune", direction = "positive",
    module_id = c(rep("M0001", 4), "M0002"), set_id = LETTERS[1:5])
  set_names <- stats::setNames(c("REACTOME_INTERLEUKIN_2_SIGNALING",
    "GOBP_NEGATIVE_REGULATION_OF_T_CELL_MEDIATED_CYTOTOXICITY",
    "KEGG_MEDICUS_REFERENCE_TCR_PLCG_ITPR_SIGNALING_PATHWAY",
    "BIOCARTA_IL2_1PATHWAY", "GOCC_MHC_CLASS_II_PROTEIN_COMPLEX"), modules$set_id)
  pairs <- data.frame(set_a = c("A", "A", "A", "B"), set_b = c("B", "C", "E", "C"),
    jaccard = c(.2, .1, .9, .3), overlap_coef = c(.9, .7, 1, .4),
    edge = c(TRUE, FALSE, TRUE, TRUE))
  jaccard <- lisa_gene_contacts_module_labels(modules, pairs, set_names, "jaccard")
  overlap <- lisa_gene_contacts_module_labels(modules, pairs, set_names, "overlap_coef")
  expect_identical(jaccard$medoid_set_id, c("B", "E"))
  expect_identical(overlap$medoid_set_id, c("A", "E"))
  expect_identical(jaccard$n_sets, c(4L, 1L))
  expect_identical(jaccard$label, c("Negative regulation of T cell mediated cytotoxicity",
    "MHC class II protein complex"))
  expect_identical(overlap$label[[1L]], "Interleukin 2 signaling")
  expect_identical(jaccard$keywords[[1L]], "cytotoxicity / il2 / interleukin")
  expect_identical(lisa_contact_strip_collection(c("WP_OXIDATIVE_STRESS", "SA_BIOCARTA_TNF")),
    c("OXIDATIVE STRESS", "TNF"))
  long <- lisa_contact_set_label(lisa_contact_strip_collection(
    "GOBP_POSITIVE_REGULATION_OF_TRANSCRIPTION_FROM_RNA_POLYMERASE_II_PROMOTER_IN_RESPONSE_TO_STRESS"))
  expect_true(nchar(long) <= 60L && endsWith(long, "\u2026"))
  expect_match(long, "from RNA polymerase\u2026$")
  expect_identical(lisa_contact_module_keywords("1PATHWAY CELL 123"), "")

  # A and E have the same similarities in different orders. A bare
  # accumulation can break the tie by one bit instead of using the ID.
  modules$module_id[] <- "M0001"
  ties <- data.frame(set_a = c("A", "A", "A", "A", "B", "C", "D"),
    set_b = c("B", "C", "D", "E", "E", "E", "E"),
    jaccard = c(1, .1, .1, .2, .1, .1, 1))
  expect_identical(lisa_gene_contacts_module_labels(modules, ties, set_names, "jaccard")$medoid_set_id, "A")
  expect_identical(lisa_gene_contacts_module_labels(modules, ties[7:1, ], set_names,
    "jaccard")$medoid_set_id, "A")

  x <- lisa_gene_contacts_compute(contact_input())
  expect_identical(subset(x$module_labels, scope_id == "A_side")$medoid_set_id, c("N", "A"))
  expect_identical(names(x$module_labels), c("scope_type", "scope_id", "direction", "module_id",
    "n_sets", "medoid_set_id", "label", "keywords"))
})

test_that("module badges break leading-edge ties by set ID without changing geometry", {
  nodes <- data.frame(set_id = c("C", "B", "A"), le_n = c(3L, 4L, 4L),
    x = c(1, 0, 0), y = c(0, .5, .5))
  numbered <- lisa_contact_numbered_layout(nodes)
  expect_identical(numbered$node_number, c(3L, 2L, 1L))
  expect_identical(numbered, lisa_contact_numbered_layout(nodes[3:1, ])[3:1, ])
  expect_equal(numbered$draw_x, c(.86, .14, .14))
  expect_equal(numbered$draw_y, c(.32, .68, .68))
  expect_equal(nrow(unique(numbered[c("badge_x", "badge_y")])), 3L)
})

test_that("module summaries share name cleaning and document the actual edge filter", {
  label <- lisa_contact_set_display(c("KEGG_MEDICUS_ID", "fallback"),
    c("TCR_SIGNALING", "GOCC_MHC_CLASS_II_PROTEIN_COMPLEX_WITH_AN_UNUSUALLY_LONG_NAME"),
    "PATHWAYS")
  expect_identical(label$collection_tag, c("KEGG_MEDICUS", "GOCC"))
  expect_identical(label$set_label, c("TCR signaling",
    "MHC class II protein complex with an unusually long\u2026"))
  expect_identical(lisa_contact_set_display("BIOCARTA_IL2", NA_character_, "GOBP-C2")$set_label,
    "IL2")
  expect_match(lisa_contact_network_note(c(similarity = "jaccard", min_similarity = ".42")),
    "share at least 42% of their combined leading-edge genes;", fixed = TRUE)
  expect_match(lisa_contact_network_note(c(similarity = "overlap", min_similarity = ".5",
    min_intersection = "3")), "share at least 50% of the genes in the smaller leading edge and at least 3 genes;", fixed = TRUE)
})

test_that("static contact pages match saved incidence, cell and module tables", {
  d <- contact_input()
  d$sets$set_name[d$sets$set_id %in% c("A", "B")] <- c("BIOCARTA T cell killing", "BIOCARTA T cell killing and immune response")
  isolated <- match("I", d$sets$set_id)
  d$sets$leading_edge[[isolated]] <- c(d$sets$leading_edge[[isolated]], "NA")
  d$sets$set_size[isolated] <- 2L
  x <- lisa_gene_contacts_compute(d)
  tables <- withr::local_tempdir()
  out <- withr::local_tempdir()
  withr::local_dir(withr::local_tempdir())
  initial_device <- grDevices::dev.cur()
  again <- withr::local_tempdir()
  paths <- lisa_gene_contacts_write(x, tables)
  labels <- read.delim(paths[["module_labels"]], quote = "", colClasses = c(rep("character", 4L),
    "integer", rep("character", 3L)))
  expect_identical(labels, x$module_labels)
  pages <- lisa_gene_contacts_figures(tables, out, top_genes = 4L, max_modules = 1L, top_core = 2L)
  expect_true(all(file.exists(c(pages$pdf, stats::na.omit(pages$png), pages$source))))
  expect_equal(sum(!is.na(pages$png)), 16L)
  expect_identical(grDevices::dev.cur(), initial_device)
  expect_false(file.exists("Rplots.pdf"))
  repeat_pages <- lisa_gene_contacts_figures(tables, again, top_genes = 4L, max_modules = 1L, top_core = 2L)
  expect_identical(basename(repeat_pages$png), basename(pages$png))
  expect_identical(list.files(out), list.files(again))
  expect_true(all(vapply(unique(basename(pages$source)), function(path)
    identical(readLines(file.path(out, path)), readLines(file.path(again, path))), logical(1L))))

  index <- lisa_read_figure_source_tsv(file.path(out, "index.tsv"))
  expect_setequal(index$figure, list.files(out, pattern = "[.](png|pdf)$"))
  expect_false(anyDuplicated(index$figure) > 0L)
  expect_true(all(file.exists(file.path(out, index$source))))
  expect_true(all(grepl("_full[.](pdf|png)$", index$figure[grepl("_full_source[.]tsv[.]gz$", index$source)])))
  full <- lisa_read_figure_source_tsv(file.path(out, "modules_supercategory_pos_full_source.tsv.gz"))
  first <- subset(full, module_id == "M0001")
  manifest <- subset(pages, figure == "modules_supercategory_pos_full")
  expect_equal(sort(unique(full$pdf_page)), manifest$page)
  expect_setequal(full$module_id, subset(x$modules, scope_id == "Parent" & direction == "positive")$module_id)
  expect_identical(unique(first$gene), c("a", "a2", "u", "bridge"))
  expect_equal(nrow(first), 2L * length(unique(first$gene)))
  expect_identical(unique(first$set_id), c("B", "A"))
  expect_identical(unique(first$set_number), 1:2)
  expect_equal(first$fraction[first$gene == "bridge"], rep(.5, 2))
  le <- read.delim(paths[["leading_edges"]], quote = "")
  expect_identical(full$in_leading_edge, paste(full$set_id, full$gene) %in%
    with(subset(le, direction == "positive"), paste(set_id, gene)))
  solo_source <- read.delim(file.path(out, "modules_category_pos_full_source.tsv.gz"), quote = "",
    na.strings = NULL, colClasses = c(gene = "character"))
  expect_identical(subset(solo_source, set_id == "I")$gene, c("NA", "isolated"))
  specific <- lisa_contact_recurrence_figure(x, lisa_contact_figure_categories(x, "negative"),
    "negative", 4L, "", character(), "specificity")
  expect_match(gsub("\n", " ", ggplot2::get_labs(specific$plot)$caption), "Only genes in at least 3 gene sets and shared by two categories through different gene sets are shown.",
    fixed = TRUE)

  recurrence <- lisa_read_figure_source_tsv(file.path(out, "gene_recurrence_pos_source.tsv"))
  expect_identical(unique(recurrence$gene), c("bridge", "mixed", "u", "multi"))
  expect_equal(recurrence$n_sets_with_gene[recurrence$gene == "mixed" &
    recurrence$category_id == "Right"], 2)
  expect_equal(recurrence$n_sets_with_gene[recurrence$gene == "bridge" &
    recurrence$category_id == "Solo"], 0)
  expect_false("Missing" %in% recurrence$category_id)
  expect_equal(unique(recurrence$n_sets_measurable[recurrence$category_id == "A_side"]), 2)
  negative <- lisa_read_figure_source_tsv(file.path(out, "gene_recurrence_neg_source.tsv"))
  expect_identical(negative$category_id, "A_side")
  expect_equal(negative$n_sets_measurable, 1)
  expect_equal(unique(recurrence$gene_stat[recurrence$gene == "bridge"]), -6)
  cells <- lisa_read_figure_source_tsv(file.path(out, "category_contacts_pos_source.tsv"))
  cross <- cells[(cells$category_a == "A_side" & cells$category_b == "B_side") |
    (cells$category_b == "A_side" & cells$category_a == "B_side"), ]
  expect_setequal(cross$order_type, c("similarity", "supercategory"))
  expect_equal(cross$n_between_sets, rep(2, 4))
  expect_equal(cross$jaccard, rep(1/3, 4))
  expect_false(any(cells$category_a == "Missing" | cells$category_b == "Missing"))
  expect_false(any(cells$status == "not_evaluable"))
  expect_equal(unique(cells$between_share_scale_max), ceiling(100 * max(cells$between_share, na.rm = TRUE)) / 100)
  neg_cells <- lisa_read_figure_source_tsv(file.path(out, "category_contacts_neg_source.tsv"))
  expect_identical(neg_cells$category_a, rep("A_side", 2))
  expect_match(lisa_contact_heat_caption("Counts", c("Missing", "Solo"), 87L), "Missing; Solo", fixed = TRUE)
  expect_true(all(is.na(cells$n_between_sets[cells$status == "diagonal"])))

  modules <- lisa_read_figure_source_tsv(file.path(out, "modules_supercategory_pos_source.tsv"))
  nodes <- modules[modules$kind == "node", ]
  expect_identical(nodes$set_id, c("A", "B"))
  layout <- subset(x$layout, direction == "positive" & scope_type == "supercategory" & set_id %in% c("A", "B"))
  expect_equal(nodes$x, layout$x)
  expect_equal(nodes$y, layout$y)
  expect_identical(nodes$set_label, c("T cell killing", "T cell killing and immune response"))
  expect_identical(nodes$collection_tag, rep("BIOCARTA", 2L))
  expect_equal(nodes$node_number, c(2L, 1L))
  expect_equal(nodes$nes, c(1, 1))
  expect_equal(nodes$le_n, c(3L, 4L))
  expect_identical(nodes$is_medoid, c(TRUE, FALSE))
  expect_equal(unique(nodes$omitted_modules), 2)
  expect_identical(unique(nodes$module_label), "T cell killing")
  expect_identical(unique(nodes$module_keywords), "killing / immune")
  expect_identical(unique(nodes$medoid_set_id), "A")
  expect_equal(unique(nodes$card_position), 1)
  expect_identical(unique(nodes$module_id), "M0001")
  expect_identical(modules$set_b[modules$kind == "edge"], "B")
  expect_identical(modules$gene[modules$kind == "core"], c("a", "a2"))

  groups <- lisa_contact_figure_categories(x, "positive")
  all_cards <- lisa_contact_module_figures(x, groups, "positive", "supercategory", 6L, 10L, "")
  source <- all_cards[[1L]]$source
  edges <- subset(source, kind == "edge")
  nodes <- subset(source, kind == "node")
  expect_equal(unique(nodes$card_position), 1:3)
  expect_identical(nodes$module_id[match(edges$set_id, nodes$set_id)], edges$module_id)
  expect_identical(nodes$module_id[match(edges$set_b, nodes$set_id)], edges$module_id)
  expect_equal(edges$jaccard, c(.75, .75, .5))
  expect_equal(edges$edge_width, 1.5 * edges$jaccard)
  expect_equal(edges$edge_alpha, .85 * edges$jaccard)
  built <- ggplot2::ggplot_build(lisa_contact_module_network(nodes, edges,
    stats::setNames(rep("#637149", length(unique(nodes$colour_key))), unique(nodes$colour_key)),
    max(nodes$le_n)))
  expect_equal(built$data[[1L]]$linewidth, edges$edge_width)
  expect_equal(built$data[[1L]]$alpha, edges$edge_alpha)
  expect_identical(subset(nodes, set_id == "M")$colour_key, "multiple")
  solo <- lisa_read_figure_source_tsv(file.path(out, "modules_category_pos_source.tsv"))
  expect_equal(subset(solo, scope_id == "Solo")$isolated_sets, 1)
  expect_identical(subset(solo, scope_id == "Solo")$kind, "page")

  expect_match(pages$reason[pages$figure == "category_contacts_neg"][[1L]], "No off-diagonal")
  expect_true(any(grepl("No modules contain", pages$reason)))
  expect_error(lisa_gene_contacts_figures(tables, out, top_genes = 0), "positive integer")
})

test_that("a direction with only zero contacts still has a valid matrix legend", {
  x <- lisa_gene_contacts_compute(contact_input())
  keep <- x$cells$status == "evaluated" & x$cells$direction == "positive"
  x$cells$between_share[keep] <- 0
  groups <- lisa_contact_figure_categories(x, "positive")
  groups <- groups[groups$category_id != "Missing", ]
  pages <- lisa_contact_matrix_figure(x, groups, "positive", "", "Missing")
  for (page in pages) {
    expect_equal(unique(page$source$between_share_scale_max), 0)
    expect_match(ggplot2::get_labs(page$plot)$fill, "observed max: 0", fixed = TRUE)
    expect_no_warning(ggplot2::ggplot_build(page$plot))
  }
})

test_that("all figure families have explicit empty states without selected categories", {
  d <- contact_input()
  d$inference <- NULL
  x <- lisa_gene_contacts_compute(d)
  tables <- withr::local_tempdir()
  out <- withr::local_tempdir()
  x$module_labels <- x$module_labels[FALSE, ]
  paths <- lisa_gene_contacts_write(x, tables)
  expect_identical(readLines(paths[["module_labels"]]), paste(names(x$module_labels), collapse = "\t"))
  pages <- lisa_gene_contacts_figures(tables, out)
  expect_equal(sum(!is.na(pages$png)), 16L)
  expect_true(all(file.exists(c(pages$pdf, stats::na.omit(pages$png), pages$source))))
  expect_true(all(pages$reason == "Category inference is unavailable."))
  expect_equal(length(unique(pages$pdf)), 14L)
})

test_that("contact viewer packs saved rows, preserving witness sides and directions", {
  d <- contact_input()
  d$sets$leading_edge[[1L]] <- c(d$sets$leading_edge[[1L]], "NA")
  x <- lisa_gene_contacts_compute(d)
  path <- tempfile("contact-tables-")
  lisa_gene_contacts_write(x, path)
  data <- lisa_gene_contacts_payload(path)
  expect_identical(data$schema_version, 1L)
  expect_identical(names(data$directions), c("positive", "negative"))
  expect_true("NA" %in% data$symbols)
  expect_false(any(c("pairs", "pair_genes") %in% names(data$directions$positive)))

  for (direction in names(data$directions)) {
    p <- data$directions[[direction]]
    gene_names <- data$symbols[p$genes$gene + 1L]
    expect_setequal(gene_names, x$genes$gene[x$genes$direction == direction])
    if (direction == "positive") {
      expect_equal(p$genes$gene_stat[gene_names == "bridge"], -6)
      expect_true(any(p$core$fraction == .5))
      expect_true(length(p$edges$set_a) > 0)
      expect_identical(names(p$edges), c("scope_type", "scope_id", "set_a", "set_b", "jaccard"))
      for (i in seq_along(p$edges$set_a)) {
        a <- p$leading$gene[p$leading$set_id == p$edges$set_a[i]]
        b <- p$leading$gene[p$leading$set_id == p$edges$set_b[i]]
        expect_equal(p$edges$jaccard[i], length(intersect(a, b)) / length(union(a, b)))
      }
      expect_true(all(c("nes", "padj", "le_n", "set_label", "collection_tag") %in% names(p$sets)))
      in_card <- p$layout$scope_type == 0L & p$layout$scope_id ==
        match("A_side", data$categories$category_id) - 1L
      expect_equal(p$layout$node_number[in_card], c(1L, 2L))
      expect_identical(as.character(p$sets$collection_tag), rep("collection", length(p$sets$set_id)))
      expect_true(any(p$shared$between & p$shared$has_identical_set_witness))
      expect_true(any(!p$shared$between & p$shared$has_identical_set_witness))
      expect_true(any(p$cells$status == "not_evaluable" & is.na(p$cells$jaccard)))
      expect_true(any(p$cells$status == "evaluated" & p$cells$jaccard == 0))
      expect_true("M" %in% data$set_ids[p$leading$set_id + 1L])
    } else {
      expect_identical(as.character(gene_names), "u")
      expect_length(p$shared$cell, 0L)
    }
    shared <- p$shared
    recovered <- lapply(seq_along(shared$gene), function(i) {
      cell <- shared$cell[[i]] + 1L
      sides <- p$witness[c(shared$left[[i]], shared$right[[i]]) + 1L]
      data.frame(view = c("all", "core")[p$cells$view[[cell]] + 1L],
        direction = direction,
        category_a = as.character(data$categories$category_id[p$cells$category_a[[cell]] + 1L]),
        category_b = as.character(data$categories$category_id[p$cells$category_b[[cell]] + 1L]),
        gene = as.character(data$symbols[shared$gene[[i]] + 1L]),
        side = rep(c("a", "b"), lengths(sides)),
        set_id = as.character(data$set_ids[unlist(sides) + 1L]))
    })
    recovered <- if (length(recovered)) do.call(rbind, recovered) else x$witness[FALSE, ]
    expected <- x$witness[x$witness$direction == direction, ]
    expect_identical(lisa_gene_evidence_sort(recovered, names(expected)),
      lisa_gene_evidence_sort(expected, names(expected)))
  }

  # The same support is reused in multiple cells; duplicate rows would
  # otherwise be hidden by the compact representation.
  x$witness <- rbind(x$witness, x$witness[1L, ])
  lisa_gene_contacts_write(x, path)
  expect_error(lisa_gene_contacts_payload(path), "inconsistent witness")
})

test_that("contact viewer output is deterministic and only references local files", {
  d <- contact_input()
  d$sets$set_name[1L] <- "A & </script><script>quoted</script>"
  d$analysis_id <- "<untrusted>"
  x <- lisa_gene_contacts_compute(d, lisa_gene_contacts_params(min_similarity = .42, core_fraction = .67))
  tables <- tempfile("contact-tables-")
  tables_reversed <- tempfile("contact-tables-reversed-")
  lisa_gene_contacts_write(x, tables)
  lisa_gene_contacts_write(lapply(x, function(rows) rows[rev(seq_len(nrow(rows))), ]), tables_reversed)
  payload <- lisa_gene_contacts_payload(tables)
  expect_identical(payload, lisa_gene_contacts_payload(tables_reversed))
  expect_equal(as.numeric(payload$meta$min_similarity), .42)
  expect_equal(as.numeric(payload$meta$core_fraction), .67)
  expect_match(payload$network_note, "share at least 42% of their combined leading-edge genes", fixed = TRUE)
  expect_false(grepl("{threshold}", payload$network_note, fixed = TRUE))

  figures <- tempfile("contact-figures-")
  dir.create(figures)
  figure <- "gene_recurrence_pos.pdf"
  writeLines("Static fixture", file.path(figures, figure))
  writeLines("Do not copy", file.path(figures, "unrelated.pdf"))
  result <- lisa_gene_contacts_render_viewer(tables, tempfile("contact-viewer-"), figures)
  again <- lisa_gene_contacts_render_viewer(tables_reversed, tempfile("contact-viewer-"), figures)
  page <- paste(readLines(result$html, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  expect_identical(unname(tools::md5sum(result$html)), unname(tools::md5sum(again$html)))
  expect_identical(sort(names(result$payload_bytes)), c("data.js", "modules.js", "negative", "positive"))
  data_path <- file.path(dirname(result$html), "assets", "data.js")
  shared <- readLines(data_path, warn = FALSE, encoding = "UTF-8")
  for (asset in c("assets/data.js", "assets/modules.js")) {
    expect_identical(unname(tools::md5sum(file.path(dirname(result$html), asset))),
      unname(tools::md5sum(file.path(dirname(again$html), asset))))
  }
  expect_match(shared, "\\u003c", fixed = TRUE)
  expect_false(grepl('</script><script>quoted', shared, fixed = TRUE))
  expect_false(grepl('data-view="modules"', page, fixed = TRUE))
  expect_false(grepl('assets/modules.js', page, fixed = TRUE))
  expect_false(grepl("</script><script>quoted", page, fixed = TRUE))
  expect_match(page, "&lt;untrusted&gt;", fixed = TRUE)
  expect_false(grepl("unrelated.pdf", page, fixed = TRUE))

  # Offline smoke test: the static document's complete href/src inventory
  # works without JavaScript, even when the output is not beside the inputs.
  attributes <- regmatches(page, gregexpr('(?:href|src)="[^"]+"', page, perl = TRUE))[[1L]]
  hrefs <- sub('^[^"]+"(.*)"$', "\\1", attributes)
  expect_setequal(hrefs, setdiff(result$files, c("index.html", "assets/modules.js")))
  expect_true(all(grepl("^(assets|tables|figures)/[A-Za-z0-9_.+-]+$", hrefs)))
  expect_true(all(file.exists(file.path(dirname(result$html), hrefs))))
  expect_true(all(lisa_path_utf16_length(hrefs) <= 200))
  expect_equal(unname(tools::md5sum(file.path(tables, "witness.tsv.gz"))),
    unname(tools::md5sum(file.path(dirname(result$html), "tables/witness.tsv.gz"))))

  # Normal usage may assemble the viewer directly over existing tables and
  # figures. In that case no input file is re-written.
  unit <- tempfile("contact-unit-")
  dir.create(unit)
  expect_true(file.copy(tables, unit, recursive = TRUE))
  staged <- file.path(unit, basename(tables))
  expect_true(file.rename(staged, file.path(unit, "tables")))
  staged <- file.path(unit, "tables")
  before <- file.info(file.path(staged, "meta.tsv"))$mtime
  lisa_gene_contacts_render_viewer(staged, unit)
  expect_identical(file.info(file.path(staged, "meta.tsv"))$mtime, before)
  expect_error(lisa_gene_contacts_render_viewer(staged, file.path(staged, "viewer")),
    "separate from the input")
  expect_false(file.exists(file.path(staged, "viewer")))

  too_long <- paste0("modules_category_pos_", strrep("a", 181), ".pdf")
  file.create(file.path(figures, too_long))
  expect_error(lisa_gene_contacts_render_viewer(staged, tempfile(), figures), "LISA-PATH-003")
  writeLines("synthetic run marker", file.path(unit, "run_manifest.tsv"))
  inside <- file.path(unit, "forbidden", "viewer")
  expect_error(lisa_gene_contacts_render_viewer(staged, inside), "outside the source run")
  expect_false(file.exists(dirname(inside)))

  # The destination lock sits beside a transaction and does not make its
  # whole parent a source run. This is also a valid location for TMPDIR.
  transaction_parent <- withr::local_tempdir()
  dir.create(file.path(transaction_parent, "results.lisa.lock"))
  scratch <- file.path(transaction_parent, "scratch")
  expect_true(file.exists(lisa_gene_contacts_render_viewer(staged, scratch)$html))
  transaction <- file.path(transaction_parent, "staging")
  dir.create(transaction)
  writeLines("transaction", file.path(transaction, "run_contract.tsv"))
  expect_error(lisa_gene_contacts_render_viewer(staged, file.path(transaction, "viewer")),
    "outside the source run")
})

test_that("contact viewer supports unavailable inference and completely empty directions", {
  x <- lisa_gene_contacts_tables()
  x$meta <- data.frame(key = c("schema_version", "contacts_status"), value = c("1", "not_evaluable"))
  tables <- tempfile("empty-contacts-")
  lisa_gene_contacts_write(x, tables)
  payload <- lisa_gene_contacts_payload(tables)
  expect_identical(payload$network_note, "")
  expect_length(payload$symbols, 0L)
  for (block in payload$directions) {
    expect_length(block$genes$gene, 0L)
    expect_length(block$cells$jaccard, 0L)
    expect_length(block$witness, 0L)
    expect_length(block$scopes$scope_id, 0L)
  }
  result <- lisa_gene_contacts_render_viewer(tables, tempfile())
  expect_true(file.exists(result$html))
  expect_true(any(grepl('"contacts_status":"not_evaluable"', readLines(file.path(dirname(result$html), "assets", "data.js")), fixed = TRUE)))
  expect_equal(sum(startsWith(result$files, "tables/")), length(x))
})

test_that("viewer ships one help dialog with reading aids for every view", {
  assets <- system.file("gene-contacts", package = "lisaR")
  html <- paste(readLines(file.path(assets, "viewer.html")), collapse = " ")
  js <- paste(readLines(file.path(assets, "viewer.js")), collapse = " ")
  for (key in c("ordering", "genes", "matrix"))
    expect_true(grepl(paste0('data-help="', key, '"'), html, fixed = TRUE))
  expect_equal(lengths(regmatches(html, gregexpr("<dialog", html, fixed = TRUE))), 1L)
  card <- system.file("category-evidence", "viewer.js", package = "lisaR")
  expect_true(any(grepl('data-help="modules"', readLines(card), fixed = TRUE)))
  for (text in c("0.5", "multiassign_only", "between_sets", "same set only", "different sets",
    "9 of 16 (0.56; this is the Jaccard index)", "Supercategory card modules", "showModal()"))
    expect_match(js, text, fixed = TRUE)
  expect_false(grepl("causality|exploratory|not a P value|molecular interactions", paste(html, js)))
})

test_that("membership expectation uses distinct ranked members in measurable signed sets", {
  d <- contact_input()
  d$membership <- stats::setNames(d$sets$leading_edge, d$sets$set_id)
  d$membership$B <- c(d$membership$B, "silent", "silent")
  d$membership$C <- c(d$membership$C, "silent")
  d$membership$D <- c(d$membership$D, "bridge", "silent")
  d$membership$Z <- c(d$membership$Z, "u", "bridge")
  x <- lisa_gene_contacts_compute(d)
  row <- subset(x$genes, gene == "u" & direction == "positive")
  expect_equal(row$n_sets_member, 4)
  expect_equal(row$observed_le, 4)
  expect_equal(row$expected_le, 1 + 4/5 + 4/5 + 3/5)
  expect_equal(row$specificity, 4.5 / 3.7)
  bridge <- subset(x$genes, gene == "bridge")
  expect_equal(bridge$n_sets_member, 3)
  expect_equal(bridge$expected_le, 4/5 + 4/5 + 3/5)
  expect_equal(bridge$specificity, 2.5 / 2.7)
  expect_equal(subset(x$genes, gene == "u" & direction == "negative")$specificity, 1)
  local <- subset(x$gene_category_specificity, gene == "bridge" & category_id == "B_side")
  expect_equal(local$n_sets_member, 2)
  expect_equal(local$n_sets_le, 1)
  expect_equal(local$expected_le, 4/5 + 3/5)

  reversed <- d
  reversed$membership <- lapply(rev(d$membership), rev)
  reversed$sets <- d$sets[rev(seq_len(nrow(d$sets))), ]
  reversed$assign <- d$assign[rev(seq_len(nrow(d$assign))), ]
  expect_identical(x, lisa_gene_contacts_compute(reversed))
  no_members <- lisa_gene_contacts_compute(contact_input())
  expect_true(all(is.na(no_members$genes$expected_le)))
  expect_true(all(no_members$gene_category_specificity$membership_source == "unavailable"))
  d$membership$B <- "incorrect"
  expect_error(lisa_gene_contacts_compute(d), "conflicts with ranked membership for set B")

  measured <- list(A = c("u", "hit"), B = "u", C = "u")
  members <- list(A = c(measured$A, letters[1:8]), B = "u", C = "u")
  oracle <- lisa_gene_contacts_specificity(c("u", "hit"), c(3L, 1L), measured, members, "test")
  expect_equal(oracle$expected_le, c(2.2, .2))
  expect_gt(oracle$specificity[[2L]], 2)
  expect_lt(oracle$specificity[[1L]], 1.3)
})

test_that("specificity ranks only measurable genes with repeated between-set support", {
  genes <- data.frame(gene = c("z", "a", "weak", "local", "missing"),
    n_cells_between = c(2L, 2L, 3L, 0L, 4L), n_categories = 2L, gene_stat = -1,
    observed_le = c(3L, 3L, 2L, 10L, 4L), specificity = c(2, 2, 5, 8, NA))
  expect_identical(lisa_gene_contacts_rank_genes(genes)$gene, c("missing", "weak", "a", "z", "local"))
  expect_identical(lisa_gene_contacts_rank_genes(genes, "specificity")$gene, c("a", "z"))
  old <- data.frame(n_sets_le = 2L)
  restored <- lisa_contact_restore_columns(old, "genes", lisa_gene_contacts_tables()$genes)
  expect_equal(restored$observed_le, 2L)
  expect_true(is.na(restored$specificity))
  expect_identical(restored$membership_source, "unavailable")
})

test_that("absolute overlap and singleton incidence filters are independent", {
  d <- contact_input()
  expect_error(lisa_gene_contacts_params(min_intersection = 2.5), "min_intersection")
  expect_error(lisa_gene_contacts_params(core_singletons = 1L), "core_singletons")
  expect_error(lisa_gene_contacts_params(gene_order = "size"), "gene_order")
  opts <- lisa_gene_contacts_params(similarity = "overlap", min_intersection = 3, core_singletons = FALSE)
  x <- lisa_gene_contacts_compute(d, opts)
  baseline <- lisa_gene_contacts_compute(d)
  expect_false(subset(x$pairs, scope_type == "supercategory" & set_a == "B" & set_b == "C")$edge)
  expect_true(subset(x$pairs, scope_type == "supercategory" & set_a == "A" & set_b == "B")$edge)
  expect_identical(subset(x$cells, view == "all"), subset(baseline$cells, view == "all"))
  expect_true(subset(x$core, scope_type == "category" & gene == "isolated")$is_core)
  expect_identical(subset(x$cells, view == "core" & direction == "positive" &
    category_a == "A_side" & category_b == "Solo")$na_reason, "b:no_core_genes")
  expect_identical(x$meta$value[x$meta$key == "min_intersection"], "3")
  expect_identical(x$meta$value[x$meta$key == "core_singletons"], "FALSE")
})

test_that("saved memberships use only a hash-verified pinned TERM2GENE and ranked genes", {
  root <- withr::local_tempdir()
  path <- file.path(root, "term.tsv")
  write.table(data.frame(gs_collection = "GOBP-C2", gs_subcollection = "test", gs_name = "A",
    gs_exact_source = "test", gene_symbol = c("x", "Y", "not-ranked")), path,
    sep = "\t", quote = FALSE, row.names = FALSE)
  pin <- data.frame(config_key = "term2gene_resource", schema = "term2gene@1",
    path = "term.tsv", sha256 = lisa_sha256_file(path), resource_id = "fixture@1", analyses = "unit")
  ranking <- data.frame(symbol = c("X", "Y", "NOT-RANKED"), rank_value = c(3, 2, NA))
  sets <- data.frame(set_id = "A", set_size = 2L, le_status = "recorded")
  read <- function() lisa_gene_contacts_saved_membership(pin, ranking, sets, NULL, "unit", "GOBP-C2", root)
  expect_identical(read()$sets, list(A = c("X", "Y")))
  expect_identical(read()$source, "pinned_TERM2GENE_ranked")
  expect_identical(read()$sha256, pin$sha256)
  sets$set_size <- 3L
  expect_error(read(), "conflict with pinned ranked membership")
  cat("\n", file = path, append = TRUE)
  expect_null(read())
})

test_that("module PNG previews are capped without losing PDF pages or data", {
  skip_if_not(capabilities("cairo"))
  tables <- tempfile("contact-tables-")
  figures <- tempfile("contact-figures-")
  result <- lisa_gene_contacts_compute(contact_input())
  lisa_gene_contacts_write(result, tables)
  recorded <- lisa_gene_contacts_figures(tables, figures)
  category <- recorded[recorded$figure == "modules_category_pos", ]
  expect_gt(nrow(category), 1L)
  expect_equal(sum(!is.na(category$png)), 1L)
  expect_setequal(list.files(figures), basename(lisa_gene_contacts_required_files()[
    startsWith(lisa_gene_contacts_required_files(), "figures/")]))
  expect_false("interpretation" %in% result$meta$key)
  expect_identical(lisa_contact_set_label("PATHOGEN HIV EBV TNF NF-KB"),
    "Pathogen HIV EBV TNF NF-KB")
})

test_that("large contact TSVs round-trip and both storage forms are discoverable", {
  root <- withr::local_tempdir()
  path <- file.path(root, "fixture.tsv")
  rows <- data.frame(gene = c("NA", "X"), value = c(2, -1))
  write <- function(con) lisa_write_figure_source_tsv(rows, con)
  gz <- lisa_contact_write_tsv(path, write, threshold = 1, run_root = root)
  expect_identical(gz, paste0(path, ".gz"))
  expect_identical(lisa_contact_tsv_path(path), gz)
  expect_identical(readLines(gz), c("gene\tvalue", "NA\t2", "X\t-1"))
  expect_identical(lisa_contact_write_tsv(path, write, run_root = root), path)
  expect_identical(lisa_contact_tsv_path(gz), path)
  expect_identical(readLines(path), c("gene\tvalue", "NA\t2", "X\t-1"))
  expect_false(file.exists(gz))
})

test_that("the viewer packs and links legacy uncompressed contact files", {
  tables <- withr::local_tempdir()
  paths <- lisa_gene_contacts_write(lisa_gene_contacts_compute(contact_input()), tables)
  expected <- lisa_gene_contacts_payload(tables)
  for (path in paths[endsWith(paths, ".gz")]) {
    writeLines(readLines(path), sub("[.]gz$", "", path))
    unlink(path)
  }
  expect_identical(lisa_gene_contacts_payload(tables), expected)
  result <- lisa_gene_contacts_render_viewer(tables, tempfile("legacy-contacts-"))
  expect_true(all(file.exists(file.path(dirname(result$html),
    paste0("tables/", basename(sub("[.]gz$", "", paths)))))))
  expect_match(paste(readLines(result$html), collapse = "\n"), 'href="tables/pairs.tsv"', fixed = TRUE)
})

test_that("contact verification resolves actual files within the catalogued tier", {
  root <- withr::local_tempdir()
  path <- lisa_gene_contacts_path("A", "GOBP-C2", "core")
  files <- lisa_gene_contacts_required_files()
  actual <- sub("^tables/leading_edges[.]tsv$", "tables/leading_edges.tsv.gz", files)
  for (file in file.path(root, path, actual)) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    writeLines("fixture", file)
  }
  writeLines(c("figure\tsource", "modules_category_pos_full.png\tmodules_category_pos_full_source.tsv.gz"),
    file.path(root, path, "figures", "index.tsv"))
  ledger <- data.frame(stage = "single_de_gene_contacts", expectation = "required",
    analysis_id = "A", collection = "GOBP-C2",
    witnesses = paste0("file:", file.path(path, files), collapse = "|"))
  write_lisa_tsv(ledger, file.path(root, "expected_artifacts.tsv"))
  expect_identical(lisa_verify_gene_contacts(root), character())
  writeLines("stray", file.path(root, dirname(path), "extra.txt"))
  expect_identical(lisa_verify_gene_contacts(root), paste0("gene_contacts_inventory_mismatch:", path))
})

test_that("contacts preserve matched DE values and rank provenance", {
  input <- contact_input()
  de <- data.frame(symbol = c("u", "bridge", "mixed"),
    log2FoldChange = c(-0.84, 1.27, 8), padj = c(.034, 3.1e-5, NA),
    stat = c(-1, 2, 30), rank_value = c(1, 3, 5))
  input$statistics <- lisa_gene_contacts_saved_statistics(de, NULL, NULL, "analysis")
  x <- lisa_gene_contacts_compute(input)
  expect_identical(x$meta$value[x$meta$key == "padj_status"], "available")
  for (tab in x[c("genes", "core")]) {
    j <- match(tab$gene, de$symbol)
    expect_equal(tab$log2FC, de$log2FoldChange[j])
    expect_equal(tab$padj, de$padj[j])
    expect_equal(tab$gene_stat, de$stat[j])
    expect_equal(tab$gene_rank, de$rank_value[j])
  }
  path <- withr::local_tempdir()
  lisa_gene_contacts_write(x, path)
  payload <- lisa_gene_contacts_payload(path)
  g <- payload$directions$positive$genes
  expect_equal(g$padj[match("bridge", payload$symbols[g$gene + 1L])], 3.1e-5)
  expect_equal(g$log2FC[match("bridge", payload$symbols[g$gene + 1L])], 1.27)
  for (name in c("core", "genes")) {
    file <- file.path(path, paste0(name, ".tsv"))
    legacy <- x[[name]][setdiff(names(x[[name]]), c("log2FC", "padj",
      if (name == "genes") "gene_rank"))]
    write_lisa_tsv(legacy, file)
  }
  g <- lisa_gene_contacts_payload(path)$directions$positive$genes
  expect_true(all(is.na(g$log2FC) & is.na(g$padj)))
  expect_true(any(is.finite(g$gene_stat)))
  de$padj <- NULL
  input$statistics <- lisa_gene_contacts_saved_statistics(de, NULL, NULL, "analysis")
  x <- lisa_gene_contacts_compute(input)
  expect_identical(x$meta$value[x$meta$key == "padj_status"], "unavailable")
  expect_true(all(is.na(x$core$padj)))
})

test_that("DE ordering ranks padj then effect with missing values last", {
  genes <- data.frame(gene = c("z", "a", "missing", "best", "b", "primary"),
    fraction = c(.5, .5, .5, .5, .5, 1), padj = c(.05, .05, NA, .001, .05, NA),
    log2FC = c(3, -3, 10, 1, 2, NA), gene_stat = c(9, 1, 5, 2, 10, 0))
  expect_identical(genes$gene[lisa_contact_de_order(genes, -genes$fraction)],
    c("primary", "best", "a", "z", "b", "missing"))
  genes$padj <- NULL
  expect_identical(genes$gene[lisa_contact_de_order(genes, -genes$fraction)],
    c("primary", "missing", "z", "a", "b", "best"))
  expect_identical(lisa_contact_de_format(c(1.27, -.84, 0, NA), "log2FC"),
    c("+1.27", "-0.84", "+0.00", ""))
  expect_identical(lisa_contact_de_format(c(.034, 3.1e-5, .10, 0, NA), "padj"),
    c("0.034", "3.1e-05", "0.10", "0", ""))
})

test_that("contact DE cells show titled NA, keep numeric text together and sort missing last", {
  assets <- system.file("gene-contacts", package = "lisaR")
  css <- paste(readLines(file.path(assets, "viewer.css")), collapse = " ")
  expect_match(css, "\\.de-value[^{}]*\\{[^}]*white-space: *nowrap")
  expect_match(css, "\\.de-unavailable[^{}]*\\{[^}]*color:")
  skip_if(Sys.which("node") == "", "Node is not available")
  qa <- tempfile(fileext = ".js")
  writeLines(c(
    "const assert = require('node:assert/strict');",
    "const vm = require('node:vm'); const fs = require('node:fs');",
    "const element = () => ({textContent:'', className:'', classList:{add(x){this.owner.className += ' '+x;}}});",
    "const document = {currentScript:{dataset:{helpOnly:true}}, createElement(){",
    "  const x = element(); x.classList.owner = x; x.addEventListener = (_, f) => x.click = f; return x;",
    "}};",
    "const window = {}; vm.runInNewContext(fs.readFileSync(process.argv[2], 'utf8'), {window, document});",
    "for (const field of ['log2FC','padj','padj_b']) for (const val of [null,undefined,NaN]) {",
    "  const missing = window.lisaContactDEValue(val,field);",
    "  assert.equal(missing.textContent,'NA');",
    "  assert.equal(missing.title,'Not available in the differential expression table');",
    "  assert.match(missing.className,/de-value/); assert.match(missing.className,/de-unavailable/);",
    "}",
    "assert.equal(window.lisaContactDEValue(0.00047,'padj').textContent,'4.7e-04');",
    "assert.match(window.lisaContactDEValue(-1.25,'log2FC').className,/de-value/);",
    "const s = window.lisaContrastGeneSort();",
    "const parent = {isConnected:true, querySelector(){return null;}};",
    "const th = {classList:{add(){this.marked = true;}},setAttribute(){},",
    "  closest(){return {parentElement:parent};},replaceChildren(button){this.button=button;}};",
    "s.header(th,'padj B','padj_b',()=>{},true); assert.equal(th.classList.marked,true);",
    "const rows = [{padj_b:null},{padj_b:0.2},{padj_b:0.01},{padj_b:NaN}];",
    "th.button.click(); assert.deepEqual(Array.from(s.rows(rows),r=>r.padj_b),[0.01,0.2,null,NaN]);",
    "th.button.click(); assert.deepEqual(Array.from(s.rows(rows),r=>r.padj_b),[0.2,0.01,null,NaN]);"
  ), qa)
  result <- system2(Sys.which("node"), shQuote(c(qa, file.path(assets, "viewer.js"))),
    stdout = TRUE, stderr = TRUE)
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("a contact summary uses stored per-gene values and keeps both witness lists", {
  js <- readLines(system.file("gene-contacts", "viewer.js", package = "lisaR", mustWork = TRUE))
  cell <- paste(js[grep("function openCell(", js, fixed = TRUE):
    (grep("function network(", js, fixed = TRUE) - 1L)], collapse = "\n")
  for (token in c("data.witness[shared.left[i]].length", "data.witness[shared.right[i]].length",
                  "deValue(row?.[field], field)", "summary.append(line)", "same set only",
                  "support(i, 'left'", "support(i, 'right'"))
    expect_match(cell, token, fixed = TRUE)
})
