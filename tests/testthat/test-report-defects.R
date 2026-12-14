test_that("expanded reports remain portable and detect later tampering", {
  built <- explore_shared_bundle()
  destination <- tempfile("portable-expanded-")
  exported <- export_lisa_report(built$dir, destination, zip = FALSE)
  expect_true(file.exists(file.path(exported$report_dir, "report_index.html")))
  manifest <- read.delim(file.path(built$dir, "shareable_report_manifest.tsv"))
  expect_true(all(c(built$bundle$stylesheet, built$bundle$script,
                   built$bundle$presentation$png) %in% manifest$relative_path))
  page <- file.path(built$dir, built$bundle$attached_pages[[1]])
  old <- readBin(page, "raw", n = file.info(page)$size)
  on.exit(writeBin(old, page), add = TRUE)
  sharing <- file.path(built$dir, "shareable_report_manifest.tsv")
  saved <- readBin(sharing, "raw", n = file.size(sharing))
  on.exit(writeBin(saved, sharing), add = TRUE)
  cat("\n", file = sharing, append = TRUE)
  expect_error(export_lisa_report(built$dir, tempfile("changed-list-"), zip = FALSE),
               "LISA-EXPORT-005")
  writeBin(saved, sharing)
  cat("tampered", file = page, append = TRUE)
  expect_error(export_lisa_report(built$dir, tempfile("tampered-"), zip = FALSE),
               "LISA-EXPORT-005")
})

test_that("unequal counts in both directions are described without implying balance", {
  sets <- data.frame(category_id = "IMMUNE", category_display_name = "Immune",
    pathway = paste0("S", seq_len(238)), NES = c(rep(2, 237), -1),
    padj = .01, leadingEdge = "G", eligible_for_gsea = TRUE)
  de <- data.frame(symbol = "G", log2FC = 1, padj = .01)
  evidence <- lisaR:::build_lisa_category_evidence(sets, de,
    analysis_id = "A", collection = "GOBP-C2", tier = "core")
  card <- evidence$categories
  expect_equal(card$n_significant_positive_sets, 237)
  expect_equal(card$n_significant_negative_sets, 1)
  expect_identical(card$support_state, "mixed_direction_support")
  viewer <- paste(readLines(system.file("category-evidence", "viewer.js", package = "lisaR")), collapse = "\n")
  expect_match(viewer, "Significant sets include both NES directions", fixed = TRUE)
  expect_false(grepl("· ${c.support_state.replaceAll", viewer, fixed = TRUE))
})

test_that("category help omits input-P caveats without adding a replacement", {
  html <- lisaR:::lisa_hommel_help_html()
  expect_match(html, "(familywise error).</p>", fixed = TRUE)
  expect_false(grepl("assuming valid input P values", html, fixed = TRUE))
  expect_false(grepl("The category statistics depend on the GSEA P values", html, fixed = TRUE))
  expect_false(grepl("genes are not independent", html, fixed = TRUE))
})

test_that("identical comparison and direction appear once in plot subtitles", {
  p <- ggplot2::ggplot()
  result <- lisaR:::lisa_apply_plot_context(p, comparison_subtitle = "Higher in treated",
    positive_direction = "Higher in treated")
  expect_identical(result$labels$subtitle, "Higher in treated")
  distinct <- lisaR:::lisa_apply_plot_context(p, comparison_subtitle = "A vs B",
    positive_direction = "Higher in treated")
  expect_identical(distinct$labels$subtitle, "A vs B\nHigher in treated")
})

test_that("refreshing expanded receipts leaves untouched checksums authoritative", {
  root <- tempfile("expanded-receipts-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  writeLines("original", file.path(root, "report_index.html"))
  writeLines("new page", file.path(root, "page.html"))
  manifest <- data.frame(relative_path = c("report_index.html", "page.html"),
    role = "page", bytes = "9", sha256 = "recorded-original-hash", integrity = "sha256")
  lisaR:::write_lisa_tsv(manifest, file.path(root, "shareable_report_manifest.tsv"))
  attachment <- list(pages = "page.html", stylesheet = NA_character_, script = NA_character_)
  lisaR:::lisa_explore_refresh_shareable_manifest(root, attachment)
  refreshed <- read.delim(file.path(root, "shareable_report_manifest.tsv"))
  expect_identical(refreshed$sha256[refreshed$relative_path == "report_index.html"],
    "recorded-original-hash")
  expect_identical(refreshed$sha256[refreshed$relative_path == "page.html"],
    lisaR:::lisa_sha256_file(file.path(root, "page.html")))
})
