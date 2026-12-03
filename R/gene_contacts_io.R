# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Read one saved single-DE unit without regenerating evidence
#'
#' The per-unit membership and palette are the effective snapshots written
#' from the pinned dictionary and category map by run_LISA_DE(). The annotated
#' table supplies measurements, not assignment keys, and the ledger can
#' supply measurements or eligibility for otherwise absent rows.
#' @noRd
lisa_gene_contacts_read_unit <- function(run_dir, analysis_id, collection, tier) {
  run_dir <- lisa_existing_run_root(run_dir)
  for (label in list(analysis_id, collection, tier)) {
    if (!is.character(label) || length(label) != 1L || is.na(label) ||
        !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", label))
      stop("LISA-CONTACT-010 analysis_id, collection and tier must be exact run IDs.", call. = FALSE)
  }
  # Completed promoted runs store outputs at the root. A full-work staging
  # copy is never scanned; accept its parent run's one canonical output tree.
  root <- run_dir
  unit_path <- file.path("outputs", "single_de", analysis_id, paste0("collection_", collection))
  if (!dir.exists(file.path(root, unit_path))) {
    candidates <- list.files(root, pattern = "^\\.ls-[[:xdigit:]]{12}$", full.names = TRUE, all.files = TRUE)
    candidates <- candidates[dir.exists(file.path(candidates, unit_path))]
    if (length(candidates) != 1L)
      stop("LISA-CONTACT-011 expected one saved single-DE collection for ", analysis_id, "/", collection, ".", call. = FALSE)
    root <- candidates[[1L]]
  }
  unit <- file.path(root, unit_path)
  files <- list()
  read <- function(path, kind, required = FALSE) {
    if (!file.exists(path)) {
      if (required) stop("LISA-CONTACT-012 missing ", kind, ": ", basename(path), ".", call. = FALSE)
      return(NULL)
    }
    path <- normalizePath(path, winslash = "/", mustWork = TRUE)
    if (!lisa_path_within(path, run_dir))
      stop("LISA-CONTACT-012 unit input is outside the source run: ", kind, ".", call. = FALSE)
    files[[paste0("input_", kind, "_path")]] <<- substring(path, nchar(run_dir) + 2L)
    files[[paste0("input_", kind, "_sha256")]] <<- lisa_sha256_file(path)
    lisa_evidence_read(path)
  }
  scoped <- function(x, label) {
    expected <- c(analysis_id = analysis_id, comparison = analysis_id,
      collection = collection, analysis_collection = collection, universe = collection,
      lisa_universe = collection, tier = tier, lisa_dictionary = tier)
    for (column in intersect(names(expected), names(x))) {
      allowed <- expected[[column]]
      if (column == "tier" && identical(tier, "expanded")) allowed <- c("core", "expanded")
      if (length(setdiff(lisa_gene_contacts_ids(x[[column]]), allowed)))
        stop("LISA-CONTACT-013 ", label, " conflicts with requested ", column, ".", call. = FALSE)
    }
    x
  }
  gsea <- list.files(file.path(unit, "enrichment"), pattern = "_GSEA_.*_annotated[.]tsv$", full.names = TRUE)
  gsea <- gsea[startsWith(basename(gsea), paste0(analysis_id, "_GSEA_"))]
  if (length(gsea) != 1L)
    stop("LISA-CONTACT-011 expected one full annotated GSEA table; found ", length(gsea), ".", call. = FALSE)
  qc <- function(suffix) file.path(unit, "qc", paste0(analysis_id, suffix, ".tsv"))
  input <- function(suffix) file.path(unit, "inputs", paste0(analysis_id, suffix, ".tsv"))
  g <- scoped(read(gsea[[1L]], "annotated_gsea", TRUE), "Annotated GSEA")
  ledger <- scoped(read(qc("_GSEA_universe_ledger"), "universe_ledger"), "GSEA ledger")
  ranking_qc <- scoped(read(qc("_ranking_qc"), "ranking_qc", TRUE), "Ranking QC")
  cutoff <- unique(lisa_evidence_num(ranking_qc$gsea_padj_cutoff))
  if (length(cutoff) != 1L || !is.finite(cutoff))
    stop("LISA-CONTACT-013 run GSEA cutoff is not uniquely recorded in ranking QC.", call. = FALSE)
  cutoff <- lisa_validate_gsea_padj_cutoff(cutoff)

  membership <- read(file.path(unit, "qc", "lisa_category_membership.tsv"), "dictionary_membership", TRUE)
  palette <- read(file.path(unit, "qc", "lisa_category_palette.tsv"), "category_map", TRUE)
  lisa_require_columns(membership, c("gene_set_id", "category_id"), "Pinned dictionary membership")
  lisa_require_columns(palette, "category_id", "Pinned category map")
  label <- function(column, aliases, fallback = NA_character_) {
    value <- lisa_evidence_column(palette, c(column, aliases), fallback)
    value[is.na(value) | !nzchar(value)] <- fallback
    as.character(value)
  }
  category <- unique(data.frame(category_id = palette$category_id,
    category_name = label("display_name", "category_display_name", ""),
    supercategory_id = label("macrogroup_id", NULL, ""),
    supercategory_name = label("macrogroup_name", NULL, ""),
    macro_order = lisa_evidence_num(lisa_evidence_column(palette, "macrogroup_order", NA)),
    child_order = lisa_evidence_num(lisa_evidence_column(palette, "category_order_within_macrogroup", NA))))
  if (anyDuplicated(category$category_id))
    stop("LISA-CONTACT-013 inconsistent category metadata in saved category map.", call. = FALSE)
  category <- category[lisa_evidence_order(category$macro_order, category$supercategory_id,
    category$child_order, category$category_id), , drop = FALSE]
  idx <- match(membership$category_id, category$category_id)
  names <- category$category_name[idx]
  names[is.na(names) | !nzchar(names)] <- membership$category_id[is.na(names) | !nzchar(names)]
  assign <- data.frame(set_id = membership$gene_set_id, category_id = membership$category_id,
    category_name = names,
    supercategory_id = category$supercategory_id[idx], supercategory_name = category$supercategory_name[idx])
  assign <- assign[assign$category_id %in% setdiff(lisa_gene_contacts_ids(assign$category_id),
    "OTHER_UNCLASSIFIED"), , drop = FALSE]
  sets <- lisa_gene_contacts_saved_sets(g, ledger, assign$set_id)

  inference <- scoped(read(file.path(unit, "lisa_tables",
    paste0(analysis_id, "_LISA_category_inference.tsv")), "category_inference"), "Category inference")
  if (!is.null(inference)) {
    lisa_require_columns(inference, c("category_id", "status", "category_p_adjusted", "alpha"), "Category inference")
    inference$category_p_adjusted <- lisa_evidence_num(inference$category_p_adjusted)
    inference$alpha <- lisa_evidence_num(inference$alpha)
    inference <- unique(inference)
    if (anyDuplicated(inference$category_id))
      stop("LISA-CONTACT-013 ambiguous category inference for the requested unit.", call. = FALSE)
  }
  ranking <- read(input("_ranked_genes"), "gsea_ranking")
  resolution <- read(file.path(root, "config", "resource_resolution.tsv"), "resource_resolution")
  ranked_membership <- lisa_gene_contacts_saved_membership(resolution, ranking,
    sets, ledger, analysis_id, collection, root)
  if (!is.null(ranked_membership)) {
    files$term2gene_resource_id <- ranked_membership$id
    files$term2gene_resource_sha256 <- ranked_membership$sha256
  }
  statistics <- lisa_gene_contacts_saved_statistics(
    read(input("_standardized_DE"), "standardized_de"),
    read(qc("_input_column_mapping"), "de_column_mapping"),
    ranking, analysis_id)
  index <- read(file.path(root, "config", "de_index.tsv"), "de_index")
  contrast <- unique(index$positive_direction[index$analysis_id %in% analysis_id])
  identity <- read(file.path(root, "code_identity.tsv"), "run_code_identity")
  if (!is.null(identity)) identity <- identity[identity$package %in% "lisaR", , drop = FALSE]
  recorded <- function(x) {
    vals <- lisa_gene_contacts_ids(as.character(x))
    if (length(vals) == 1L) vals[[1L]] else "unavailable"
  }
  installed <- utils::packageDescription("lisaR")
  provenance <- c(list(lisaR_version = installed$Version,
    lisaR_commit = recorded(c(installed[["Config/lisaR/source-commit"]], installed$RemoteSha)),
    run_lisaR_version = recorded(identity$package_version),
    run_lisaR_commit = recorded(identity$package_commit),
    positive_contrast = recorded(contrast)), files)
  list(run_dir = run_dir, analysis_id = analysis_id, collection = collection, tier = tier,
    gsea_padj_cutoff = cutoff, sets = sets, assign = assign, inference = inference,
    membership = ranked_membership$sets, membership_source = ranked_membership$source,
    statistics = statistics, category_order = stats::setNames(seq_len(nrow(category)), category$category_id),
    provenance = provenance)
}

lisa_gene_contacts_saved_sets <- function(g, ledger, mapped) {
  lisa_require_columns(g, c("pathway", "NES", "padj"), "Full annotated GSEA")
  if (is.null(ledger)) ledger <- data.frame(pathway = character())
  lisa_require_columns(ledger, "pathway", "GSEA universe ledger")
  if (anyDuplicated(ledger$pathway))
    stop("LISA-CONTACT-014 GSEA universe ledger requires unique pathway IDs.", call. = FALSE)
  normalize <- function(x) {
    raw <- lisa_evidence_column(x, "leadingEdge", NA_character_)
    tested <- lisa_evidence_column(x, "gsea_result_status", NA_character_)
    raw[!is.na(tested) & tested != "tested" & !is.na(raw) & !nzchar(raw)] <- NA_character_
    le <- lapply(raw, lisa_evidence_genes)
    encoded <- vapply(le, paste, character(1L), collapse = ";")
    encoded[is.na(raw)] <- NA_character_
    data.frame(set_id = as.character(x$pathway),
      nes = lisa_evidence_num(lisa_evidence_column(x, "NES", NA_real_)),
      padj = lisa_evidence_num(lisa_evidence_column(x, "padj", NA_real_)),
      set_size = lisa_evidence_num(lisa_evidence_column(x, "size", NA_real_)),
      eligible_for_gsea = as.logical(lisa_evidence_column(x, "eligible_for_gsea", NA)),
      le = encoded)
  }
  result <- unique(normalize(g))
  duplicate <- result$set_id[duplicated(result$set_id)]
  if (length(duplicate)) {
    id <- lisa_gene_contacts_ids(duplicate)[[1L]]
    rows <- result[result$set_id %in% id, , drop = FALSE]
    conflict <- names(rows)[vapply(rows, function(x) length(unique(x)) > 1L, logical(1L))]
    stop("LISA-CONTACT-014 conflicting GSEA ", paste(conflict, collapse = "/"), " for set ", id, ".", call. = FALSE)
  }
  universe <- normalize(ledger)
  ids <- lisa_gene_contacts_ids(c(mapped, result$set_id, universe$set_id))
  from_g <- match(ids, result$set_id)
  from_u <- match(ids, universe$set_id)
  sets <- data.frame(set_id = ids)
  for (name in setdiff(names(result), "set_id")) {
    a <- result[[name]][from_g]
    b <- universe[[name]][from_u]
    if (any(!is.na(a) & !is.na(b) & a != b))
      stop("LISA-CONTACT-014 annotated GSEA and ledger disagree on ", name, ".", call. = FALSE)
    a[is.na(a)] <- b[is.na(a)]
    sets[[name]] <- a
  }
  label <- unique(data.frame(set_id = g$pathway,
    set_name = lisa_evidence_column(g, "gene_set_name", "")))
  label <- lisa_gene_evidence_sort(label[!is.na(label$set_name) & nzchar(label$set_name), , drop = FALSE],
    c("set_id", "set_name"))
  sets$set_name <- label$set_name[match(ids, label$set_id)]
  sets$set_name[is.na(sets$set_name)] <- ids[is.na(sets$set_name)]
  sets$le_status <- rep("recorded", length(ids))
  sets$le_status[is.na(sets$le)] <- "not_recorded"
  sets$le_status[!is.na(sets$le) & !nzchar(sets$le)] <- "empty"
  sets$leading_edge <- lapply(sets$le, lisa_evidence_genes)
  sets$le <- NULL
  sets
}

lisa_gene_contacts_saved_statistics <- function(de, mapping, ranking, analysis_id) {
  d <- lisa_gene_evidence_de(de, analysis_id, mapping)
  if (anyDuplicated(d$symbol))
    stop("LISA-CONTACT-015 standardized DE requires unique symbols.", call. = FALSE)
  if (!is.null(ranking)) {
    lisa_require_columns(ranking, c("symbol", "rank_value"), "Saved GSEA ranking")
    if (anyDuplicated(ranking$symbol))
      stop("LISA-CONTACT-015 saved GSEA ranking requires unique symbols.", call. = FALSE)
  }
  genes <- lisa_gene_contacts_ids(c(d$symbol, ranking$symbol))
  i <- match(genes, d$symbol)
  j <- match(genes, ranking$symbol)
  explicit <- intersect(c("statistic", "stat", "wald_stat", "t"), names(de))
  measured <- is.finite(lisa_evidence_num(lisa_gene_evidence_col(de, explicit)))[match(genes, de$symbol)]
  source <- rep("unavailable", length(genes))
  statistic <- d$statistic[i]
  recovered <- which(is.finite(statistic) & !(measured %in% TRUE))
  source[recovered] <- paste0("standardized_DE:rank_value<-", d$rank_source[i[recovered]])
  if (length(explicit)) source[which(measured)] <- paste0("standardized_DE:", explicit[[1L]])
  rank <- if (is.null(ranking)) d$rank_value[i] else lisa_evidence_num(ranking$rank_value[j])
  de_values <- data.frame(padj = d$de_fdr, log2FC = d$log2FC)
  data.frame(gene = genes, gene_stat = statistic, gene_rank = rank, stat_source = source,
    log2FC = lisa_contact_de_column(de_values, "log2FC")[i],
    padj = lisa_contact_de_column(de_values, "padj")[i])
}

# Resolve either storage format without requiring readers to know the writer's
# compression policy. Keep the nominal path when neither file is present.
lisa_contact_tsv_path <- function(path) {
  alternate <- ifelse(endsWith(path, ".gz"), sub("[.]gz$", "", path), paste0(path, ".gz"))
  ifelse(grepl("[.]tsv([.]gz)?$", path) & !file.exists(path) & file.exists(alternate),
    alternate, path)
}

# Use actual serialized size, not the in-memory size of an R data frame.
# Writers receive an open connection and do not depend on compression.
lisa_contact_write_tsv <- function(path, writer, compress = FALSE,
    run_root = getOption("lisaR.run_root", NULL), threshold = 5e6) {
  write <- function(target, compressed) {
    con <- if (compressed) gzfile(target, "wt", encoding = "UTF-8") else
      file(target, "wt", encoding = "UTF-8")
    on.exit(close(con))
    writer(con)
  }
  if (compress) {
    target <- paste0(path, ".gz")
    lisa_guarded_write(target, function(tmp) write(tmp, TRUE), run_root = run_root)
  } else {
    staged <- tempfile("contact-tsv-")
    on.exit(unlink(staged))
    write(staged, FALSE)
    target <- path
    if (file.size(staged) > threshold) {
      target <- paste0(path, ".gz")
      lisa_guarded_write(target, function(tmp) {
        input <- file(staged, "rb")
        on.exit(close(input))
        output <- gzfile(tmp, "wb")
        on.exit(close(output), add = TRUE)
        repeat {
          bytes <- readBin(input, "raw", n = 1024L * 1024L)
          if (!length(bytes)) break
          writeBin(bytes, output)
        }
      }, run_root = run_root)
    } else {
      lisa_guarded_copy(staged, target, overwrite = TRUE, run_root = run_root)
    }
  }
  # A rebuild may change formats. Remove the previous form only after the
  # new file is in place, so publication never loses a complete table.
  previous <- if (identical(path, target)) paste0(path, ".gz") else path
  if (file.exists(previous)) lisa_guarded_delete(previous, run_root = run_root)
  target
}

#' Write contact tables outside their immutable source run
#' @noRd
lisa_gene_contacts_write <- function(result, out_dir) {
  run_dir <- attr(result, "run_dir", exact = TRUE)
  if (!is.null(run_dir) && !is.null(lisa_path_relative_within(out_dir, run_dir)))
    stop("LISA-CONTACT-020 out_dir must be outside the source run.", call. = FALSE)
  out_dir <- lisa_run_root(out_dir)
  tables <- names(lisa_gene_contacts_tables())
  compressed <- c("pairs", "pair_genes", "core", "cell_genes", "witness")
  paths <- stats::setNames(character(length(tables)), tables)
  for (name in c(setdiff(tables, "meta"), "meta")) {
    paths[[name]] <- lisa_contact_write_tsv(file.path(out_dir, paste0(name, ".tsv")), function(con) {
      # Use the same exact numeric representation as category inference.
      fields <- lisa_tsv_safe_fields(lisa_inference_exact_columns(result[[name]]))
      utils::write.table(fields, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
    }, compress = name %in% compressed, run_root = out_dir)
  }
  paths
}

# Use only the run's recorded artifact, never the current project registry.
# The ledger identifies the effective collection; reapply its selection to
# resolve names shared by different collection families.
lisa_gene_contacts_saved_membership <- function(resolution, ranking, sets, ledger,
    analysis_id, collection, root) {
  needed <- c("config_key", "resource_id", "schema", "path", "sha256")
  if (is.null(ranking) || is.null(resolution) || !all(needed %in% names(resolution)))
    return(NULL)
  pin <- resolution[which(resolution$config_key == "term2gene_resource" &
    resolution$schema == "term2gene@1"), , drop = FALSE]
  if ("analyses" %in% names(pin))
    pin <- pin[vapply(strsplit(pin$analyses, "[,;[:space:]]+"),
      function(ids) analysis_id %in% ids || !length(ids), logical(1L)), , drop = FALSE]
  pin <- unique(pin[needed])
  if (nrow(pin) != 1L || is.na(pin$path) || !nzchar(pin$path) ||
      is.na(pin$sha256) || !grepl("^[[:xdigit:]]{64}$", pin$sha256))
    return(NULL)
  path <- if (fs::is_absolute_path(pin$path)) pin$path else file.path(root, pin$path)
  if (!file.exists(path) || !identical(lisa_sha256_file(path), tolower(pin$sha256)))
    return(NULL)
  lisa_require_columns(ranking, c("symbol", "rank_value"), "Saved GSEA ranking")
  ranked <- ranking$symbol[is.finite(lisa_evidence_num(ranking$rank_value))]
  ids <- sets$set_id[sets$le_status == "recorded"]
  term <- as.data.frame(readr::read_tsv(path, col_types = readr::cols(.default = "c"),
    progress = FALSE, num_threads = 1L))
  # The already observed set IDs capture the run's C2 source filter.
  c2 <- lisa_gene_contacts_ids(infer_source_family(ids))
  term <- select_lisa_term2gene_universe(term, collection, c2, ids)
  term <- term[term$gs_name %in% ids & term$gene_symbol %in% ranked, , drop = FALSE]
  members <- split(term$gene_symbol, term$gs_name)
  size <- lengths(members[ids])
  reported <- sets$set_size[match(ids, sets$set_id)]
  if ("ranked_set_size" %in% names(ledger)) {
    saved <- lisa_evidence_num(ledger$ranked_set_size[match(ids, ledger$pathway)])
    reported[is.na(reported)] <- saved[is.na(reported)]
  }
  if (any(!is.finite(reported)) || any(reported != size))
    stop("LISA-CONTACT-016 recorded GSEA sizes conflict with pinned ranked membership.", call. = FALSE)
  list(sets = members, source = "pinned_TERM2GENE_ranked", id = pin$resource_id,
    sha256 = tolower(pin$sha256))
}
