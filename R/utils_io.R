# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# This file is part of lisaR, free software under the GNU General Public
# License version 3 (GPL-3). See the DESCRIPTION file and
# <https://www.gnu.org/licenses/gpl-3.0.html>.

# `text_columns` names further identifier columns, such as the symbol column a
# study declares, that must keep their exact text.
read_lisa_tsv <- function(path, required = TRUE, text_columns = character()) {
  if (!file.exists(path)) {
    if (isTRUE(required)) {
      stop("Required TSV file does not exist: ", path, call. = FALSE)
    }
    return(data.frame())
  }
  if (file.info(path)$size == 0) {
    return(data.frame())
  }
  first_lines <- readLines(path, n = 2L, warn = FALSE)
  if (length(first_lines) == 0 || !any(nzchar(trimws(first_lines)))) {
    return(data.frame())
  }
  out <- lisa_read_tsv_table(path, lisa_tsv_classes(first_lines[[1L]], text_columns))
  lisa_restore_literal_ids(out)
}

# One table with its numbers as written in the file. The caller chooses the
# column classes and how missing identifiers are restored. A column takes its
# type from the first reading; only doubles are read again, as text.
lisa_read_tsv_table <- function(path, classes) {
  read <- function(classes) utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    colClasses = classes
  )
  out <- read(classes)
  doubles <- which(vapply(out, is.double, logical(1)))
  if (length(doubles) && !lisa_parses_decimals_exactly()) {
    text <- read("character")
    for (i in doubles) out[[i]] <- lisa_nearest_double(text[[i]], out[[i]])
  }
  out
}

# R converts decimal text with its own parser, which works in long double. Where
# that type is no wider than double, 17 digits, or few digits with a large
# exponent, can come back as a neighbouring number.
lisa_parses_decimals_exactly <- function() isTRUE(unname(capabilities("long.double")))

# The double nearest to each decimal text, through the C library's strtod() that
# jsonlite uses. `value` is R's own reading: it stays for a missing value, a
# signed zero and any text that is not a plain decimal number.
lisa_nearest_double <- function(text, value = suppressWarnings(as.numeric(text))) {
  if (lisa_parses_decimals_exactly()) return(value)
  text <- trimws(text)
  decimal <- which(grepl("^-?(0|[1-9][0-9]*)([.][0-9]+)?([eE][-+]?[0-9]+)?$", text))
  if (!length(decimal)) return(value)
  nearest <- jsonlite::fromJSON(paste0("[", paste(text[decimal], collapse = ","), "]"))
  moved <- which(nearest != value[decimal])
  value[decimal[moved]] <- nearest[moved]
  value
}

# `exact_columns` names further numeric columns that enter a threshold or a
# ranking. Their text is read back as the same number.
write_lisa_tsv <- function(x, path, exact_columns = character()) {
  x <- lisa_exact_decision_columns(x, exact_columns)
  lisa_guarded_write(path, function(target) utils::write.table(lisa_tsv_safe_fields(x), file = target, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = ""))
  invisible(path)
}

lisa_require_columns <- function(x, columns, label = deparse(substitute(x))) {
  missing <- setdiff(columns, names(x))
  if (length(missing) > 0) {
    stop(
      label,
      " is missing required column(s): ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

lisa_is_absolute_path <- function(path) {
  if (length(path) != 1L || is.na(path) || !nzchar(as.character(path))) {
    return(FALSE)
  }
  path <- gsub("\\\\", "/", path.expand(as.character(path)))
  if (startsWith(path, "//?/") || startsWith(path, "//./")) {
    stop("Windows device-path namespaces are not supported.", call. = FALSE)
  }
  if (grepl("^[A-Za-z]:(?:$|[^/])", path, perl = TRUE)) {
    stop("Windows drive-relative paths are not supported.", call. = FALSE)
  }
  # Three or more leading slashes still denote the POSIX filesystem root.
  # Test this before the UNC branch so such paths are never rebased as if they
  # were relative input.
  if (startsWith(path, "///")) {
    return(TRUE)
  }
  if (startsWith(path, "//")) {
    if (!grepl("^//[^/]+/[^/]+(?:/|$)", path, perl = TRUE)) {
      stop("Incomplete UNC paths are not supported.", call. = FALSE)
    }
    return(TRUE)
  }
  startsWith(path, "/") || grepl("^[A-Za-z]:/", path)
}

lisa_rscript_executable <- function() {
  suffix <- if (.Platform$OS.type == "windows") ".exe" else ""
  path <- file.path(R.home("bin"), paste0("Rscript", suffix))
  if (!file.exists(path) || dir.exists(path)) {
    stop("The Rscript executable is unavailable.", call. = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

lisa_norm_path <- function(path, base_dir = getwd()) {
  if (is.na(path) || !nzchar(path)) {
    return(path)
  }
  if (lisa_is_absolute_path(path)) {
    return(path)
  }
  file.path(base_dir, path)
}

lisa_empty_df <- function(columns) {
  stats::setNames(
    as.data.frame(rep(list(character()), length(columns)), stringsAsFactors = FALSE),
    columns
  )
}

# Identifiers are text, never numbers: "001", "1" and "1e3" are three different
# names. Statistics and all other columns keep the usual type detection.
lisa_run_id_columns <- function() {
  c("analysis_id", "analysis_a", "analysis_b", "analysis_A", "analysis_B",
    "contrast_id", "contrast_a", "contrast_b")
}

# Labels that lisaR always states: both sides of a contrast, and the encoded
# figure titles, where a missing title is written as "%00".
lisa_stated_label_columns <- function() {
  c("contrast_a_label", "contrast_b_label", "label_A", "label_B",
    "figure_title_encoded", "figure_subtitle_encoded")
}

lisa_text_id_columns <- function() {
  c(lisa_run_id_columns(), "output_id", "comparison", "label", "label_a", "label_b",
    lisa_stated_label_columns(), "contrast_label", "symbol", "human_symbol", "gene_symbol", "gene_name", "SYMBOL",
    "external_gene_name", "gene", "gene_id", "feature_id", "source_id", "mapped_id",
    "gene_set_id", "gs_name", "pathway", "source_pathway", "category_id", "macrogroup_id",
    "original_id", "output_gene_id")
}

lisa_tsv_classes <- function(header, text_columns = character()) {
  columns <- strsplit(header, "\t", fixed = TRUE)[[1L]]
  classes <- lisa_category_tsv_classes(header)
  classes[columns %in% c(lisa_text_id_columns(), text_columns)] <- "character"
  classes
}

# The same rule for the installed report scripts, which read with read.delim().
lisa_tsv_id_classes <- function(path) {
  header <- readLines(path, n = 1L, warn = FALSE)
  if (!length(header) || !nzchar(header)) return(NA)
  columns <- strsplit(header, "\t", fixed = TRUE)[[1L]]
  ifelse(columns %in% lisa_text_id_columns(), "character", NA_character_)
}

lisa_read_de_csv <- function(path, text_columns = character()) {
  columns <- names(utils::read.csv(path, nrows = 1L, check.names = FALSE, colClasses = "character"))
  utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
    colClasses = ifelse(columns %in% c(lisa_text_id_columns(), text_columns), "character", NA_character_))
}

# lisaR writes a missing value as an empty field, so "NA" in a run identifier
# is that identifier. Gene symbols keep the usual meaning of NA: missing.
# Readers that keep the text of every column use this function alone.
lisa_restore_run_ids <- function(x) {
  literal <- function(value, rows = TRUE) {
    missing <- is.na(value) & rows
    if (is.character(value) && any(missing)) value[missing] <- "NA"
    value
  }
  for (column in intersect(lisa_run_id_columns(), names(x))) x[[column]] <- literal(x[[column]])
  # The output of a contrast takes the contrast identifier by default. In other
  # tables output_id names a gene, so a missing value there stays missing.
  if (all(c("contrast_id", "output_id") %in% names(x)))
    x$output_id <- literal(x$output_id, !is.na(x$contrast_id) & nzchar(x$contrast_id))
  # A label that was not declared is the identifier itself. Where a label can
  # be missing, the identifier of the row decides.
  for (column in intersect(lisa_stated_label_columns(), names(x))) x[[column]] <- literal(x[[column]])
  source <- c(label = "analysis_id", label = "contrast_id", contrast_label = "contrast_id",
    label_a = "analysis_a", label_b = "analysis_b")
  for (i in which(names(source) %in% names(x) & source %in% names(x)))
    x[[names(source)[[i]]]] <- literal(x[[names(source)[[i]]]], x[[source[[i]]]] %in% "NA")
  # Evidence metadata and the selection of a report store them by row.
  if (all(c("key", "value") %in% names(x)))
    x$value <- literal(x$value, x$key %in% c(lisa_run_id_columns(), "analyses", "contrasts"))
  x
}

lisa_restore_literal_ids <- function(x) {
  x <- lisa_restore_run_ids(x)
  # A column without any value is missing, as it was with type detection. An
  # empty run identifier stays "": as NA, write.table() would save it as the
  # text "NA", which is a valid identifier.
  for (column in intersect(setdiff(lisa_text_id_columns(), lisa_run_id_columns()), names(x))) {
    value <- x[[column]]
    if (is.character(value) && length(value) && all(is.na(value) | !nzchar(value)))
      x[[column]] <- rep(NA, length(value))
  }
  x
}

lisa_decision_columns <- function() {
  c("padj", "FDR", "adj.P.Val", "qvalue", "p.adjust", "pvalue", "PValue", "P.Value", "p_val",
    "pval", "min_padj", "source_padj", "min_source_padj", "gsea_padj_cutoff", "ora_padj_cutoff",
    "rank_value", "log2FoldChange", "log2FC", "logFC")
}

# write.table() keeps 15 significant digits, which can move a value across an
# inclusive cutoff or merge two adjacent ranks. Only the values that 15 digits
# do not reproduce are written with more; other columns are untouched.
lisa_exact_decision_columns <- function(x, exact_columns = character()) {
  if (!is.data.frame(x) || !nrow(x)) return(x)
  for (column in intersect(c(lisa_decision_columns(), exact_columns), names(x))) {
    value <- x[[column]]
    if (!is.double(value) || !is.null(attr(value, "class"))) next
    text <- sprintf("%.15g", value)
    inexact <- which(is.finite(value) & lisa_nearest_double(text) != value)
    if (!length(inexact)) next
    text[inexact] <- sprintf("%.17g", value[inexact])
    text[is.na(value) & !is.nan(value)] <- NA_character_
    x[[column]] <- text
  }
  x
}

# Pin the saved inference/support schema before read.table's type inference:
# an entirely missing count otherwise becomes logical, not integer.
lisa_category_tsv_classes <- function(header) {
  columns <- strsplit(header, "\t", fixed = TRUE)[[1L]]
  counts <- c("minimum_enriched_sets", "n_sets_total", "n_sets_eligible",
    "n_sets_evaluable", "n_sets_missing_p", "n_sets_not_eligible_or_absent",
    "n_positive_NES", "n_negative_NES", "n_zero_NES", "n_missing_NES", "family_size")
  numbers <- c("category_p_adjusted", "minimum_enriched_pct", "coverage_pct",
    "alpha", "confidence_level")
  classes <- rep(NA_character_, length(columns))
  classes[columns %in% counts] <- "integer"
  classes[columns %in% numbers] <- "numeric"
  classes
}

# TSVs are unquoted by contract: escape record/field separators in text,
# including factors and headings, without altering numeric or missing values.
lisa_tsv_safe_fields <- function(x) {
  escape <- function(value) {
    value <- gsub("\t", "\\t", value, fixed = TRUE)
    value <- gsub("\r", "\\r", value, fixed = TRUE)
    gsub("\n", "\\n", value, fixed = TRUE)
  }
  for (field in names(x)) {
    if (is.character(x[[field]]) || is.factor(x[[field]]))
      x[[field]] <- escape(as.character(x[[field]]))
  }
  names(x) <- escape(names(x))
  x
}
