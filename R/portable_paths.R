# Physical names are separate from scientific identifiers and labels.
# Existing runs retain their recorded paths and are never renamed.
lisa_path_utf16_length <- function(path) {
  vapply(enc2utf8(path), function(x) {
    bytes <- iconv(x, from = "UTF-8", to = "UTF-16LE", toRaw = TRUE)[[1L]]
    if (is.null(bytes)) stop("A path cannot be encoded for Windows.", call. = FALSE)
    length(bytes) / 2L
  }, numeric(1), USE.NAMES = FALSE)
}

lisa_assert_portable_path <- function(path, windows = .Platform$OS.type == "windows",
                                      limit = 240L) {
  if (!isTRUE(windows) || !length(path)) return(invisible(path))
  sizes <- lisa_path_utf16_length(gsub("\\\\", "/", path))
  bad <- which(sizes > limit)
  if (length(bad)) {
    i <- bad[[which.max(sizes[bad])]]
    stop("LISA-PATH-001 path requires ", sizes[[i]],
      " UTF-16 units; the portable budget is ", limit, ": ", path[[i]],
      ". Use a shorter project/output directory (for example D:/lisa/riaz), ",
      "or shorter analysis and contrast IDs, then validate again. ",
      "Existing results have not been renamed.", call. = FALSE)
  }
  parts <- strsplit(gsub("\\\\", "/", path), "/", fixed = TRUE)
  bad_name <- vapply(parts, function(x) any(grepl(
    "^(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])([.]|$)|[. ]$",
    x[nzchar(x)], ignore.case = TRUE)), logical(1))
  if (any(bad_name)) stop("LISA-PATH-002 Windows reserved filename: ",
    path[which(bad_name)[[1L]]], ". Choose another name.", call. = FALSE)
  invisible(path)
}

lisa_short_staging_path <- function(output_dir, run_id) {
  # Bind both identities, retain exclusive creation and collision refusal.
  key <- digest::digest(paste(output_dir, run_id, sep = "\n"),
    algo = "sha256", serialize = FALSE)
  file.path(dirname(output_dir), paste0(".ls-", substr(key, 1L, 12L)))
}

lisa_contrast_plot_stem <- function(comparison, prefix, plot_set) {
  key <- digest::digest(paste(comparison, prefix, sep = "\n"),
    algo = "sha256", serialize = FALSE)
  subset <- c(all = "all", same_direction = "same", opposite_direction = "opp")
  stopifnot(plot_set %in% names(subset))
  paste0("cx_", substr(key, 1L, 12L), "_", subset[[plot_set]])
}

lisa_check_run_paths <- function(output_dir, de_index, contrast_index,
    collections, prefix, report, windows = .Platform$OS.type == "windows",
    dictionary = NULL, gene_contacts = FALSE, dictionary_tier = "core") {
  ledger <- lisa_expected_artifacts(de_index, contrast_index,
    lisa_collection_registry(collections), output_dir,
    file_label_prefix = prefix,
    plot_formats = names(report$formats)[unlist(report$formats)],
    source_data = isTRUE(report$source_data), recipes = isTRUE(report$recipes),
    requested_report_mode = report$mode,
    category_evidence = isTRUE(report$category_evidence),
    category_nes_variants = report$category_nes_variants,
    gene_contacts = gene_contacts, dictionary_tier = dictionary_tier)
  paths <- unlist(strsplit(ledger$witnesses, "|", fixed = TRUE), use.names = FALSE)
  paths <- sub("^(file|dir):", "", paths[grepl("^(file|dir):", paths)])
  lock <- paste0(output_dir, ".lisa.lock")
  stage <- file.path(lisa_short_staging_path(output_dir, "planned"), "run")
  output_dir <- file.path(output_dir, "run")
  relative <- paths
  destinations <- c(file.path(output_dir, paths), file.path(stage, paths))
  if (identical(report$mode, "full")) {
    full <- lisa_full_product_paths(de_index, contrast_index, collections,
      dictionary, report, prefix)
    relative <- c(relative, full$report, setdiff(full$completion, full$work))
    work_root <- lisa_full_work_path(stage, windows = windows)
    work <- lisa_full_staged_paths(full$work, windows = windows)
    destinations <- c(destinations, file.path(output_dir, full$report),
      file.path(stage, full$report), file.path(output_dir, setdiff(full$completion, full$work)),
      file.path(stage, setdiff(full$completion, full$work)), file.path(work_root, full$inputs),
      file.path(work_root, work))
  }
  lisa_assert_report_paths(file.path("run", relative))
  temporary <- file.path(dirname(destinations), ".lisa-write-123456789abc.json")
  lisa_assert_portable_path(c(destinations, temporary, lock), windows = windows)
  invisible(TRUE)
}

# A contrast ID uniquely identifies a contrast in the project index. Keep the
# old namespace separate: a new contrast ID can equal another legacy owner.
# Readers and completion of saved products retain their existing layout.
lisa_contrast_gene_layout <- function(row, collection = NULL, project_dir = NULL) {
  id <- lisa_safe_id(row$contrast_id, "contrast_id")
  output <- lisa_contrast_output_id(row)
  current <- file.path("outputs/gene_level/contrasts", id)
  previous <- file.path("outputs/gene_level/category_contrasts", paste(id, output, sep = "_"))
  legacy <- !is.null(project_dir) && dir.exists(file.path(project_dir, previous))
  if (legacy && dir.exists(file.path(project_dir, current))) {
    stop("Found two gene-product directories for contrast ", id, ".", call. = FALSE)
  }
  relative <- if (legacy) previous else current
  prefix <- "genes"
  if (!is.null(collection)) {
    relative <- file.path(relative, paste0("collection_", lisa_safe_id(collection, "collection")))
    if (legacy) prefix <- paste(output, collection, "contrast_gene_level", sep = "_")
  }
  list(relative = relative, prefix = prefix)
}

# Enumerate potential FULL products from identifiers, never from enrichment
# results. Some categories may have no signal, but their possible filenames
# must be admitted before GSEA. Sidecars are written before policy pruning.
lisa_full_product_paths <- function(de_index, contrast_index, collections,
                                     dictionary, report, file_label_prefix = "semantic",
                                     source_run = NULL) {
  work <- inputs <- character()
  final <- c("artifacts/code_identity.tsv", "artifacts/full_products_inventory.tsv")
  formats <- names(report$formats)[unlist(report$formats)]
  if (!length(formats)) formats <- "png" # renderers' intermediate preview
  suffixes <- c(paste0(".", formats), "_source.tsv", "_recipe.R")
  component <- function(x) gsub("^_|_$", "",
    gsub("_+", "_", gsub("[^A-Za-z0-9._-]+", "_", x)))
  categories <- function(collection, analysis = NULL) {
    if (is.null(dictionary)) return(character())
    keep <- dictionary$universe == collection
    if (!is.null(analysis) && "analysis_id" %in% names(dictionary))
      keep <- keep & dictionary$analysis_id == analysis
    unique(as.character(dictionary$category_id[keep]))
  }
  for (analysis in as.character(de_index$analysis_id)) for (collection in collections) {
    row <- de_index[as.character(de_index$analysis_id) == analysis, , drop = FALSE]
    matrix_columns <- intersect(lisa_extension_matrix_columns(), names(row))
    has_matrix <- any(vapply(matrix_columns, function(column)
      any(!is.na(row[[column]]) & nzchar(as.character(row[[column]]))), logical(1)))
    cats <- component(categories(collection, analysis))
    gene <- file.path("outputs/gene_level/single_de", analysis,
      paste0("collection_", collection))
    prefix <- paste(analysis, collection, "gene_level", sep = "_")
    tables <- c("leading_edge_gene_pathways.tsv", "gene_category_contributions.tsv",
      "category_gene_support_summary.tsv")
    work <- c(work, file.path(gene, c(tables, paste0(prefix, "_", tables))),
      file.path("effective_inputs", paste0(analysis, "_", matrix_columns, ".tsv")))
    canonical <- file.path("outputs/single_de", analysis, paste0("collection_", collection))
    inputs <- c(inputs, file.path(canonical, "inputs", paste0(analysis, "_standardized_DE.tsv")),
      file.path(canonical, "enrichment", paste0(analysis, "_GSEA_", file_label_prefix, "_annotated.tsv")),
      file.path(canonical, "lisa_tables", paste0(analysis, "_", file_label_prefix, "_GSEA_category_summary.tsv")))
    target <- file.path("artifacts", analysis, collection)
    families <- list(gene_cards = c("category_gene_cards", "_category_gene_card"),
      volcano = c("category_volcano_overlays", "_category_volcano_overlay"),
      heatmap = c("leading_edge_gene_heatmaps", "_leading_edge_gene_heatmap"))
    if (!has_matrix) families$heatmap <- NULL
    for (product in names(families)) {
      spec <- families[[product]]
      stems <- if (!length(cats)) character() else paste0(if (product == "heatmap") paste0(collection, "_gene_level_") else "", cats, spec[2])
      names <- unlist(lapply(stems, function(stem) {
        if (product == "heatmap") c(paste0(stem, "_", "zscore.", formats),
          paste0(stem, c("_matrix.tsv", "_recipe.R"))) else paste0(stem, suffixes)
      }), use.names = FALSE)
      work <- c(work, file.path(gene, spec[1], c(names,
        paste0(if (product == "heatmap") paste(collection, "gene_level", sep = "_") else prefix, "_", spec[1], "_index.tsv"), paste0("README_", spec[1], ".txt"))))
      final <- c(final, file.path(target, product, names))
    }
    for (product in c("member_gene_sets", "kegg")) {
      names <- c(unlist(lapply(categories(collection, analysis), paste0, suffixes), use.names = FALSE), "plot_manifest.tsv")
      final <- c(final, file.path(target, product, names))
    }
  }
  # Selected-FULL completion also produces recurrent-gene and paired products.
  # These paths live in the final run (the integrated FULL core uses only the
  # three per-category gene families above).
  completion <- work
  for (analysis in as.character(de_index$analysis_id)) for (collection in collections) {
    gene <- file.path("outputs/gene_level/single_de", analysis, paste0("collection_", collection))
    prefix <- paste(analysis, collection, "gene_level", sep = "_")
    completion <- c(completion, file.path(gene, "recurrent_gene_screen", c(
      paste0(prefix, c("_recurrent_gene_screen.tsv", "_top_recurrent_genes.tsv",
        "_recurrent_gene_screen_index.tsv", paste0("_top_recurrent_genes", suffixes))),
      "README_recurrent_gene_screen.txt")))
  }
  contrast_collections <- lisa_collection_registry(collections)
  contrast_collections <- contrast_collections$analysis_collection[contrast_collections$run_contrasts]
  for (i in seq_len(nrow(contrast_index))) for (collection in contrast_collections) {
    row <- contrast_index[i, , drop = FALSE]
    owner <- paste(row$contrast_id, row$output_id, sep = "_")
    cats <- categories(collection)
    inputs <- c(inputs, file.path("outputs/category_contrasts", owner,
      paste0("collection_", collection), "lisa_tables",
      paste0(row$output_id, "_", file_label_prefix, "_GSEA_category_contrast.tsv")))
    for (product in c("contrast_profile", "contrast_heatmap")) {
      final <- c(final, file.path("artifacts/contrasts", owner, collection, product,
        unlist(lapply(component(cats), paste0, suffixes), use.names = FALSE)))
    }
    layout <- lisa_contrast_gene_layout(row, collection, source_run)
    gene <- layout$relative
    prefix <- layout$prefix
    # Card ranks can have as many digits as there are dictionary categories.
    cards <- paste0(sprintf(paste0("%0", max(2L, nchar(length(cats))), "d"),
      seq_along(cats)), "_", gsub("[^A-Za-z0-9]+", "_", cats), "_card")
    completion <- c(completion, file.path(gene, "contrast_category_cards",
      c(unlist(lapply(cards, paste0, suffixes)), "contrast_category_cards_index.tsv")),
      file.path(gene, paste0(prefix, c("_paired_gene_evidence.tsv",
        "_contrast_category_gene_summary.tsv", "_contrast_gene_level_tables.xlsx",
        "_paired_gene_heatmap_index.tsv", "_manifest.tsv", "_paired_gene_products_empty.tsv",
        paste0("_paired_gene_heatmap", suffixes)))),
      file.path(gene, "contrast_gene_category_network", paste0(collection,
        c("_network_edges.tsv", "_network_manifest.tsv", "_contrast_gene_category_network_index.tsv",
          paste0("_category_gene_network", suffixes)))))
  }
  list(work = unique(work), inputs = unique(inputs), report = unique(final),
    completion = unique(completion))
}

# Only the dictionary is needed to plan filenames, not the large term2gene input.
lisa_path_dictionary <- function(pipeline, species) {
  reference <- lisa_select_pipeline_resource_references(pipeline)$references$dictionary_resource
  resource <- lisa_resolve_dictionary_resource(reference$logical_id,
    version = reference$version, species = species, modality = pipeline$profile)
  read_lisa_tsv(resource$path)
}

# The selected report builder renders directly under its new output folder,
# without a .ls/full_work tree. Read saved summaries, not the original inputs.
lisa_check_selected_full_paths <- function(source, output_dir, de_index,
    contrast_index, existing = character(), windows = .Platform$OS.type == "windows") {
  summaries <- list.files(file.path(source, "outputs/single_de"),
    pattern = "_GSEA_category_summary[.]tsv$", recursive = TRUE, full.names = TRUE)
  dictionary <- lapply(summaries, function(path) {
    parts <- strsplit(gsub("\\\\", "/", path), "/")[[1L]]
    collection <- sub("^collection_", "", parts[length(parts) - 2L])
    if (!parts[length(parts) - 3L] %in% de_index$analysis_id) return(NULL)
    x <- read_lisa_tsv(path)
    if (!"category_id" %in% names(x)) return(NULL)
    data.frame(universe = collection, category_id = x$category_id,
      analysis_id = parts[length(parts) - 3L])
  })
  dictionary <- unique(do.call(rbind, dictionary))
  report <- list(formats = c(png = TRUE, svg = TRUE, pdf = TRUE))
  paths <- lisa_full_product_paths(de_index, contrast_index,
    unique(dictionary$universe), dictionary, report, source_run = source)
  relative <- unique(c(existing, paths$completion))
  lisa_assert_report_paths(relative)
  destinations <- file.path(output_dir, relative)
  lisa_assert_portable_path(c(destinations,
    file.path(dirname(destinations), ".lisa-write-123456789abc.json")), windows = windows)
  invisible(TRUE)
}

# A finished report reserves forty UTF-16 units for its Windows destination.
lisa_assert_report_paths <- function(paths, limit = 200L) {
  if (!length(paths)) return(invisible(TRUE))
  sizes <- lisa_path_utf16_length(paths)
  if (any(sizes > limit)) {
    i <- which.max(sizes)
    stop("LISA-PATH-003 the report would not open on Windows: a path inside ",
      "the report requires ", sizes[[i]], " UTF-16 units (limit ", limit,
      "). Shorten analysis or contrast names, then validate again. Path: ",
      paths[[i]], call. = FALSE)
  }
  invisible(TRUE)
}

# Windows-only scratch roots: Linux/macOS retain the original full_work tree.
lisa_full_work_path <- function(run_dir, windows = .Platform$OS.type == "windows") {
  if (!isTRUE(windows)) return(file.path(run_dir, "full_work"))
  path <- lisa_short_staging_path(run_dir, "full-products")
  file.path(dirname(path), sub("^[.]ls-", ".lf-", basename(path)))
}

lisa_full_staged_paths <- function(paths, windows = .Platform$OS.type == "windows") {
  if (!isTRUE(windows)) return(paths)
  families <- c(category_gene_cards = "g", category_volcano_overlays = "v",
                leading_edge_gene_heatmaps = "h")
  for (family in names(families)) {
    hit <- grepl(paste0("/", family, "/"), paths, fixed = TRUE)
    paths[hit] <- file.path(families[[family]], basename(paths[hit]))
  }
  paths
}

lisa_full_family_dir <- function(project_dir, ordinary, family,
    short = identical(Sys.getenv("LISA_INTERNAL_SHORT_FULL"), "true")) {
  if (isTRUE(short)) file.path(project_dir, family) else ordinary
}
