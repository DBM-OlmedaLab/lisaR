# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

lisa_contact_collection_pattern <- function() {
  prefixes <- paste0("GOBP|GOCC|GOMF|GO_BP|GO_CC|GO_MF|REACTOME|KEGG_MEDICUS|",
    "KEGG_LEGACY|KEGG|WP|WIKIPATHWAYS|BIOCARTA|PID|HALLMARK|PANTHER|",
    "NETPATH|SA_BIOCARTA|SA|SIG|ST|NABA")
  paste0("^(", prefixes, ")[_[:space:]]+")
}

lisa_contact_strip_collection <- function(x) {
  trimws(gsub("[_[:space:]]+", " ", sub(lisa_contact_collection_pattern(),
    "", x, ignore.case = TRUE)))
}

lisa_contact_set_label <- function(name, limit = 60L) {
  words <- strsplit(name, " ", fixed = TRUE)[[1L]]
  # The database names are often all caps. Keep compact alphanumeric
  # identifiers and familiar acronyms, rather than all short words.
  identifier <- grepl("^[A-Z0-9-]{2,10}$", words) &
    grepl("[A-Z]", words) & grepl("[0-9]", words)
  aliases <- c("ATP", "BCR", "BRAF", "CD", "DNA", "EGFR", "ERK", "FGF", "GTP",
    "EBV", "HBV", "HCV", "HIV", "HPV", "HLA", "IFN", "IGF", "JAK", "MAPK", "MHC", "MRNA", "MTOR", "NAD", "NFKB", "NF-KB",
    "NK", "PDGF", "PKA", "PKC", "RNA", "RRNA", "STAT", "TCR", "TGFB", "TLR",
    "TNF", "TRNA", "VEGF")
  if (!length(words)) return("")
  next_word <- c(tolower(words[-1L]), "")
  immune_cell <- toupper(words) %in% c("T", "B") & next_word %in% c("cell", "cells")
  acronym <- toupper(words) %in% aliases | immune_cell | words %in% c("II", "III", "IV", "VI")
  words[acronym] <- toupper(words[acronym])
  words[!identifier & !acronym] <- tolower(words[!identifier & !acronym])
  label <- paste(words, collapse = " ")
  label <- paste0(toupper(substr(label, 1L, 1L)), substring(label, 2L))
  if (nchar(label) <= limit) return(label)
  head <- substr(label, 1L, limit - 1L)
  boundary <- regexpr(" [^ ]*$", head)[[1L]]
  if (boundary > 0L) head <- substr(head, 1L, boundary - 1L)
  paste0(head, "\u2026")
}

# Both renderers use the same set-name cleaning as the medoid label.
lisa_contact_set_display <- function(set_id, set_name, collection) {
  absent <- is.na(set_name) | !nzchar(trimws(set_name))
  set_name[absent] <- set_id[absent]
  clean <- lisa_contact_strip_collection(set_name)
  clean[!nzchar(clean)] <- set_id[!nzchar(clean)]
  pattern <- paste0(lisa_contact_collection_pattern(), ".*$")
  prefix <- function(x) toupper(sub(pattern, "\\1", x, ignore.case = TRUE))
  from_id <- grepl(pattern, set_id, ignore.case = TRUE)
  from_name <- grepl(pattern, set_name, ignore.case = TRUE)
  tag <- ifelse(from_id, prefix(set_id), ifelse(from_name, prefix(set_name), collection))
  data.frame(set_label = vapply(clean, lisa_contact_set_label, character(1L),
    limit = 55L, USE.NAMES = FALSE), collection_tag = as.character(tag))
}

lisa_contact_module_keywords <- function(names) {
  stop_words <- c("signaling", "signalling", "pathway", "pathways", "regulation",
    "positive", "negative", "process", "cell", "cells", "cellular", "response", "activity",
    "family", "reference", "mediated", "involved", "via", "by", "of", "and", "the", "in",
    "to", "a", "an", "are", "for", "from", "into", "not", "with", "dependent", "associated",
    "beta", "alpha", "gamma", "delta", "subunit", "related", "regulates", "regulatory",
    "activated", "activation", "complex", "formation", "protein", "proteins", "binding",
    "gobp", "gocc", "gomf", "kegg", "reactome", "biocarta", "medicus", "pid", "wp")
  tokens <- strsplit(tolower(names), "[^[:alnum:]]+")
  # Count a token once per gene set; discard numeric-only terms and
  # numbered stop words such as the BioCarta suffix "1pathway".
  words <- unlist(lapply(tokens, unique), use.names = FALSE)
  words <- words[nchar(words) >= 3L & grepl("[[:alpha:]]", words) &
    !sub("^[0-9]+", "", words) %in% stop_words]
  if (!length(words)) return("")
  counts <- table(words)
  paste(utils::head(names(counts)[lisa_evidence_order(-as.integer(counts), names(counts))], 3L),
    collapse = " / ")
}

# Mean similarity has the same denominator (n_sets - 1) for every
# candidate in a module. Summing recorded within-module pairs therefore
# accounts for implicit zero pairs without allocating a dense matrix.
lisa_gene_contacts_module_labels <- function(modules, pairs, set_names, metric) {
  ids <- modules$set_id
  left <- match(pairs$set_a, ids)
  right <- match(pairs$set_b, ids)
  within <- modules$module_id[left] == modules$module_id[right]
  i <- c(left[within], right[within])
  totals <- numeric(length(ids))
  if (length(i)) {
    weights <- split(rep(pairs[[metric]][within], 2L), i)
    # Sort the summands so identical similarity multisets also tie on
    # platforms where sum() cannot accumulate at extended precision.
    totals[as.integer(names(weights))] <- vapply(weights,
      function(x) sum(sort(x, method = "radix")), numeric(1L))
  }
  names <- unname(set_names[ids])
  absent <- is.na(names) | !nzchar(trimws(names))
  names[absent] <- ids[absent]
  clean <- lisa_contact_strip_collection(names)
  clean[!nzchar(clean)] <- ids[!nzchar(clean)]
  groups <- split(seq_along(ids), factor(modules$module_id, levels = unique(modules$module_id)))
  medoid <- vapply(groups, function(rows) {
    best <- max(totals[rows])
    # Discard only round-off at the precision of the stored similarities.
    tied <- rows[best - totals[rows] <= 8 * .Machine$double.eps * best]
    tied[lisa_evidence_order(ids[tied])[[1L]]]
  }, integer(1L), USE.NAMES = FALSE)
  cbind(modules[medoid, c("scope_type", "scope_id", "direction", "module_id"), drop = FALSE],
    data.frame(n_sets = unname(lengths(groups)), medoid_set_id = ids[medoid],
      label = vapply(clean[medoid], lisa_contact_set_label, character(1L), USE.NAMES = FALSE),
      keywords = vapply(groups, function(rows) lisa_contact_module_keywords(clean[rows]),
        character(1L), USE.NAMES = FALSE)))
}
