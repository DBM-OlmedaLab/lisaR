# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# GPL-3; see DESCRIPTION and <https://www.gnu.org/licenses/gpl-3.0.html>.

#' Build the long, complete gene-by-set matrix behind one extended card
#' @noRd
lisa_contact_module_incidence <- function(genes, sets, leading, label, padj_available = NULL) {
  sets <- sets[lisa_evidence_order(-sets$le_n, sets$set_id), ]
  genes <- genes[lisa_contact_de_order(genes, -genes$fraction, padj_available = padj_available), ]
  nr <- nrow(genes)
  ns <- nrow(sets)
  set <- rep(seq_len(ns), times = nr)
  gene <- rep(seq_len(nr), each = ns)
  membership <- paste(leading$gene, leading$set_id, sep = "\t")
  data.frame(
    genes[gene, c("scope_type", "scope_id", "direction", "module_id"), drop = FALSE],
    module_label = rep(label, nr * ns),
    set_number = set, set_id = sets$set_id[set], set_name = sets$set_label[set],
    gene = genes$gene[gene],
    in_leading_edge = paste(genes$gene[gene], sets$set_id[set], sep = "\t")[seq_len(nr * ns)] %in% membership,
    genes[gene, c("n_sets_with_gene", "n_sets_measurable", "fraction", "is_core", "gene_stat",
      "gene_rank", "stat_source", "log2FC", "padj"), drop = FALSE],
    row.names = NULL)
}

#' Draw a printable block with globally numbered set columns
#' @noRd
lisa_contact_full_module_page <- function(x, title, subtitle, page_label) {
  graphics::par(mar = c(1, 1, 1, 1))
  graphics::plot.new()
  graphics::plot.window(c(0, 100), c(0, 100), xaxs = "i", yaxs = "i")
  graphics::text(1, 98, title, adj = c(0, 1), font = 2, cex = 1.13, col = "#243b50")
  graphics::text(1, 91, subtitle, adj = c(0, 1), cex = .82)
  graphics::text(99, 98, page_label, adj = c(1, 1), cex = .73)
  rows <- x[!duplicated(x$gene), ]
  sets <- x[!duplicated(x$set_number), ]
  y <- 84 - seq_len(nrow(rows)) * 1.44
  columns <- if (nrow(sets) == 1L) 41 else seq(19, 60, length.out = nrow(sets))
  graphics::rect(0, y - .70, 100, y + .70, border = NA,
    col = rep(c("#F0F5FA", "white"), length.out = nrow(rows)))
  graphics::text(1, 84, "Gene", adj = 0, font = 2, cex = .72)
  graphics::text(columns, 84, sets$set_number, font = 2, cex = .72)
  graphics::text(c(66, 75, 82, 89, 97), 84, c("Sets / total", "Fraction", "Core", "log2FC", "padj"),
    font = 2, cex = .72)
  graphics::text(1, y, rows$gene, adj = 0, cex = .70)
  present <- which(x$in_leading_edge)
  graphics::points(columns[match(x$set_number[present], sets$set_number)],
    y[match(x$gene[present], rows$gene)], pch = 16, cex = .65, col = "#2070A2")
  graphics::text(66, y, paste(rows$n_sets_with_gene, rows$n_sets_measurable, sep = " / "), cex = .70)
  graphics::text(75, y, sprintf("%.1f%%", rows$fraction * 100), cex = .70)
  graphics::text(82, y, ifelse(rows$is_core, "yes", "no"), cex = .70)
  fc <- rows$log2FC
  graphics::text(89, y, lisa_contact_de_format(fc, "log2FC"),
    col = ifelse(!is.finite(fc) | fc == 0, "#465568",
      ifelse(fc < 0, "#B94B25", "#2070A2")), cex = .70)
  graphics::text(97, y, lisa_contact_de_format(rows$padj, "padj"), cex = .70)
  graphics::text(1, 18, "Numbered gene sets", adj = 0, font = 2, cex = .74)
  key <- paste(sets$set_number, sets$set_name, sep = "  ")
  i <- seq_along(key) - 1L
  graphics::text(1 + 50 * (i %/% 10L), 16 - 1.45 * (i %% 10L), key, adj = 0, cex = .69)
}

#' Write the full module PDF and its long source TSV without holding all modules in memory
#' @noRd
lisa_contact_save_full_modules <- function(tables, groups, direction, type, out_dir, stem, no_categories) {
  ids <- lisa_contact_module_scope_ids(groups, type)
  labels <- tables$module_labels
  labels <- labels[labels$scope_type == type & labels$direction == direction & labels$scope_id %in% ids, ]
  labels <- labels[lisa_evidence_order(match(labels$scope_id, ids), -labels$n_sets, labels$module_id), ]
  core <- tables$core
  core <- core[core$scope_type == type & core$direction == direction & core$scope_id %in% ids, ]
  members <- tables$modules
  members <- members[members$scope_type == type & members$direction == direction & members$scope_id %in% ids, ]
  scoped <- function(x) split(seq_len(nrow(x)), match(x$scope_id, ids))
  by_scope <- lapply(list(members = members, core = core, labels = labels), scoped)
  leading <- tables$leading_edges[tables$leading_edges$direction == direction, ]
  by_set <- split(seq_len(nrow(leading)), leading$set_id)
  sets <- tables$sets
  sets <- cbind(sets, lisa_contact_set_display(sets$set_id, sets$set_name,
    tables$meta$value[match("collection", tables$meta$key)]))
  pdf <- file.path(out_dir, paste0(stem, ".pdf"))
  source <- file.path(out_dir, paste0(stem, "_source.tsv"))
  png <- file.path(out_dir, paste0(stem, ".png"))
  lisa_assert_report_paths(basename(c(pdf, png, paste0(source, ".gz"))))
  reason <- if (nrow(labels)) "" else if (nrow(groups)) "No measurable modules in the selected scopes." else no_categories
  padj_available <- "available" %in% tables$meta$value[tables$meta$key == "padj_status"]
  header <- lisa_contact_module_incidence(core[0L, ], sets[0L, ], leading[0L, ], "")
  header$pdf_page <- integer()
  page <- 0L
  draw <- function(plot) {
    if (page == 1L) lisa_guarded_write(png, function(path) {
      grDevices::png(path, width = 13, height = 11, units = "in", res = 160,
        type = "cairo", bg = "white")
      on.exit(grDevices::dev.off())
      plot()
    }, run_root = out_dir)
    plot()
  }
  lisa_guarded_write(pdf, function(pdf_path) {
    grDevices::cairo_pdf(pdf_path, width = 13, height = 11, bg = "white")
    on.exit(grDevices::dev.off())
    source <<- lisa_contact_write_tsv(source, function(con) {
      lisa_write_figure_source_tsv(header, con)
      if (!nrow(labels)) {
        page <<- 1L
        draw(function() print(lisa_contact_empty_page("Full module gene matrices", direction, reason, header)$plot))
      }
      for (id in names(by_scope$labels)) {
        scope_members <- members[by_scope$members[[id]], ]
        scope_core <- core[by_scope$core[[id]], ]
        name <- groups[[paste0(type, "_name")]][match(ids[as.integer(id)], groups[[paste0(type, "_id")]])]
        members_by_module <- split(scope_members$set_id, scope_members$module_id)
        core_by_module <- split(seq_len(nrow(scope_core)), scope_core$module_id)
        for (i in by_scope$labels[[id]]) {
          module <- labels$module_id[i]
          set_ids <- members_by_module[[module]]
          incidence <- lisa_contact_module_incidence(scope_core[core_by_module[[module]], ],
            sets[match(set_ids, sets$set_id), ],
            leading[unlist(by_set[set_ids], use.names = FALSE), ], labels$label[i], padj_available)
          genes <- unique(incidence$gene)
          gene_block <- (match(incidence$gene, genes) - 1L) %/% 44L
          set_block <- (incidence$set_number - 1L) %/% 20L
          partition <- gene_block * ceiling(length(set_ids) / 20L) + set_block + 1L
          incidence$pdf_page <- page + partition
          for (part in sort(unique(partition), method = "radix")) {
            block <- incidence[partition == part, ]
            page <<- page + 1L
            draw(function() lisa_contact_full_module_page(block, paste(module, labels$label[i], sep = " | "),
              paste(name, direction, lisa_contact_extended_note, sep = " | "),
              sprintf("Page %d | genes %d-%d of %d", page, min(match(block$gene, genes)),
                max(match(block$gene, genes)), length(genes))))
          }
          utils::write.table(lisa_tsv_safe_fields(incidence), con, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE, na = "")
        }
      }
    }, compress = TRUE, run_root = out_dir)
  }, run_root = out_dir)
  data.frame(figure = stem, page = seq_len(page), png = c(png, rep(NA_character_, page - 1L)), pdf = pdf,
    source = source, reason = reason)
}
