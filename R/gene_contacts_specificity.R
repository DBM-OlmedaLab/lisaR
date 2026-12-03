# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Compare observed recurrence with exchangeable within-set membership
#'
#' Each unique ranked member has probability le_n/member_n in its set.
#' A 0.5 pseudocount on both sides shrinks sparse ratios toward one.
#' @noRd
lisa_gene_contacts_specificity <- function(genes, observed, measured, membership, source) {
  out <- data.frame(gene = genes, n_sets_member = rep(NA_integer_, length(genes)),
    observed_le = observed, expected_le = rep(NA_real_, length(genes)),
    specificity = rep(NA_real_, length(genes)), membership_source = rep(source, length(genes)))
  if (!length(genes) || is.null(membership)) return(out)
  members <- lapply(membership[names(measured)], lisa_gene_contacts_ids)
  valid <- Map(function(le, ranked) all(le %in% ranked), measured, members)
  if (!all(unlist(valid, use.names = FALSE)))
    stop("LISA-CONTACT-016 leading edge conflicts with ranked membership for set ",
      names(measured)[which(!unlist(valid, use.names = FALSE))[[1L]]], ".", call. = FALSE)
  probability <- lengths(measured) / lengths(members)
  matched <- match(unlist(members, use.names = FALSE), genes)
  out$n_sets_member <- tabulate(matched, length(genes))
  present <- !is.na(matched)
  sums <- rowsum(rep(unname(probability), lengths(members))[present],
    matched[present], reorder = FALSE)
  out$expected_le[as.integer(rownames(sums))] <- sums[, 1L]
  out$specificity <- (out$observed_le + .5) / (out$expected_le + .5)
  out
}

lisa_gene_contacts_rank_genes <- function(genes, gene_order = "recurrence", padj_available = NULL) {
  gene_order <- match.arg(gene_order, c("recurrence", "specificity"))
  if (gene_order == "specificity") {
    genes <- genes[which(genes$n_cells_between >= 1L & genes$observed_le >= 3L &
      is.finite(genes$specificity)), , drop = FALSE]
  }
  primary <- if (gene_order == "specificity") -genes$specificity else rep(0, nrow(genes))
  genes[lisa_contact_de_order(genes, primary, -genes$n_cells_between, -genes$n_categories,
    padj_available = padj_available), , drop = FALSE]
}

#' Read a numeric DE column, including when a legacy table does not have it
#' @noRd
lisa_contact_de_column <- function(x, field) {
  value <- x[[field]]
  if (is.null(value)) return(rep(NA_real_, nrow(x)))
  value <- as.numeric(value)
  value[!is.finite(value)] <- NA_real_
  if (field == "padj") value[which(value < 0 | value > 1)] <- NA_real_
  value
}

#' Order genes on their existing primary keys, then DE measurements
#' @noRd
lisa_contact_de_order <- function(genes, ..., padj_available = NULL) {
  q <- lisa_contact_de_column(genes, "padj")
  fc <- lisa_contact_de_column(genes, "log2FC")
  if (is.null(padj_available)) padj_available <- any(!is.na(q))
  fallback <- if (padj_available) rep(0, nrow(genes)) else
    -abs(lisa_contact_de_column(genes, "gene_stat"))
  lisa_evidence_order(..., q, -abs(fc), fallback, genes$gene)
}

#' Format DE values consistently in printable contact figures
#' @noRd
lisa_contact_de_format <- function(x, field) {
  out <- rep("", length(x))
  finite <- is.finite(x)
  if (field == "log2FC") {
    out[finite] <- sprintf("%+.2f", x[finite])
  } else {
    scientific <- finite & x != 0 & x < .001
    out[scientific] <- sprintf("%.1e", x[scientific])
    decimal <- finite & !scientific
    # Do not let a vector's smallest value set the decimals for every row.
    out[decimal] <- vapply(x[decimal], function(v) {
      if (v == 0) "0" else sprintf(paste0("%.", max(0, 1 - floor(log10(signif(v, 2)))), "f"), signif(v, 2))
    }, character(1L))
  }
  out
}

lisa_contact_optional_columns <- function(name) {
  switch(name, core = c("log2FC", "padj"), genes = c("gene_rank", "log2FC", "padj",
    "n_sets_member", "observed_le", "expected_le", "specificity", "membership_source"), character())
}

lisa_contact_restore_columns <- function(x, name, prototype) {
  for (field in setdiff(lisa_contact_optional_columns(name), names(x)))
    x[[field]] <- rep(prototype[[field]][NA_integer_], nrow(x))
  if (name == "genes") {
    if (all(is.na(x$observed_le)) && "n_sets_le" %in% names(x)) x$observed_le <- x$n_sets_le
    x$membership_source[is.na(x$membership_source)] <- "unavailable"
  }
  x
}
