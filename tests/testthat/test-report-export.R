# Portable export of a finished report: short paths, rewritten references,
# warning for pages opened without their companion files, verified ZIP.

export_fixture <- function(root) {
  deep <- paste0("outputs/", strrep("deep_folder_name/", 4L),
    "CATEGORY_WITH_A_VERY_LONG_DESCRIPTIVE_NAME_source.tsv")
  figure <- paste0("artifacts/", strrep("collection_level/", 3L),
    "CATEGORY_WITH_A_VERY_LONG_DESCRIPTIVE_NAME_figure.png")
  recipe <- sub("_source.tsv$", "_recipe.R", deep)
  files <- list(
    "report_index.html" = paste0(
      "<html><body><a href=\"report_pages/qc.html#top\">QC</a>",
      "<a href=\"", deep, "\">table</a><img src=\"", figure, "\">",
      "<script>var nav={\"href\":\"", figure, "\"};</script>",
      "<a href=\"https://example.org/x.html\">web</a></body></html>"),
    "report_pages/qc.html" = paste0(
      "<html><body><a href=\"../report_index.html\">home</a>",
      "<a href=\"../", deep, "\">table</a>",
      "<img src=\"../", figure, "\"><p>outputs/not_shared/run.json</p></body></html>"),
    "report_pages/data.json" = paste0("{\"source\":\"", deep, "\",\"n\":0.25}"),
    "report_files/index.tsv" = paste0("path\tvalue\n", deep, "\t1.5\n"),
    "shareable_report_manifest.tsv" = "")
  files[[deep]] <- "gene\tNES\nFABP5\t1.25\n"
  files[[recipe]] <- "x <- read.delim(\"CATEGORY_WITH_A_VERY_LONG_DESCRIPTIVE_NAME_source.tsv\")\n"
  for (path in names(files)) {
    dir.create(dirname(file.path(root, path)), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[path]], file.path(root, path), sep = "")
  }
  dir.create(dirname(file.path(root, figure)), recursive = TRUE, showWarnings = FALSE)
  writeBin(as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x00, 0x01)), file.path(root, figure))
  paths <- setdiff(c(names(files), figure), "shareable_report_manifest.tsv")
  manifest <- data.frame(relative_path = paths, role = "page", bytes = file.info(file.path(root, paths))$size,
    sha256 = vapply(file.path(root, paths), lisaR:::lisa_sha256_file, character(1), USE.NAMES = FALSE),
    integrity = "sha256")
  manifest <- rbind(manifest, data.frame(relative_path = "shareable_report_manifest.tsv",
    role = "manifest", bytes = "SELF", sha256 = "SELF", integrity = "self-reference-not-hashed"))
  utils::write.table(manifest, file.path(root, "shareable_report_manifest.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE)
  list(deep = deep, figure = figure, recipe = recipe)
}

test_that("export shortens long paths and keeps every reference working", {
  root <- withr::local_tempdir("export-run-")
  out <- file.path(withr::local_tempdir("export-dest-"), "share")
  fx <- export_fixture(root)
  result <- export_lisa_report(root, out, name = "Study", max_path = 60L, zip = FALSE)
  report <- file.path(out, "Study")
  files <- list.files(report, recursive = TRUE)
  expect_true(all(nchar(files) <= 60L))
  expect_false(any(c(fx$deep, fx$figure) %in% files))
  expect_equal(result$relocated, 3L)
  map <- utils::read.delim(file.path(report, "report_export_map.tsv"))
  new_deep <- map$exported_path[map$original_path == fx$deep]
  new_figure <- map$exported_path[map$original_path == fx$figure]
  expect_match(new_deep, "^x/[0-9a-f]{10}_.*\\.tsv$")
  index <- paste(readLines(file.path(report, "report_index.html"), warn = FALSE), collapse = "\n")
  expect_true(grepl(paste0("href=\"", new_deep, "\""), index, fixed = TRUE))
  expect_true(grepl(paste0("\"href\":\"", new_figure, "\""), index, fixed = TRUE))
  expect_true(grepl("https://example.org/x.html", index, fixed = TRUE))
  qc <- paste(readLines(file.path(report, "report_pages/qc.html"), warn = FALSE), collapse = "\n")
  expect_true(grepl(paste0("../", new_deep), qc, fixed = TRUE))
  expect_true(grepl("href=\"../report_index.html\"", qc, fixed = TRUE))
  expect_true(grepl("outputs/not_shared/run.json", qc, fixed = TRUE))
  expect_true(grepl("src='../report_assets/lisa_export_check.png'", qc, fixed = TRUE))
  json <- readLines(file.path(report, "report_pages/data.json"), warn = FALSE)
  expect_true(grepl(new_deep, json, fixed = TRUE))
  expect_true(grepl("\"n\":0.25", json, fixed = TRUE))
  tsv <- readLines(file.path(report, "report_files/index.tsv"), warn = FALSE)
  expect_identical(tsv[[2L]], paste0(new_deep, "\t1.5"))
  # The moved recipe refers to its moved source table in its own folder.
  recipe <- readLines(file.path(report, map$exported_path[map$original_path == fx$recipe]), warn = FALSE)
  expect_true(grepl(basename(new_deep), recipe, fixed = TRUE))
  # Science is copied byte for byte.
  expect_identical(readLines(file.path(report, new_deep)), c("gene\tNES", "FABP5\t1.25"))
  expect_identical(readBin(file.path(report, new_figure), "raw", 10L),
    as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x00, 0x01)))
  manifest <- utils::read.delim(file.path(report, "shareable_report_manifest.tsv"))
  expect_setequal(manifest$relative_path, files)
  hashed <- manifest$integrity == "sha256"
  expect_identical(manifest$sha256[hashed], unname(vapply(file.path(report, manifest$relative_path[hashed]),
    lisaR:::lisa_sha256_file, character(1))))
  expect_true(file.exists(file.path(report, "README_FIRST.txt")))
})

test_that("export refuses unsafe input and never overwrites", {
  root <- withr::local_tempdir("export-run-")
  fx <- export_fixture(root)
  dest <- withr::local_tempdir("export-existing-")
  expect_error(export_lisa_report(root, dest, zip = FALSE), "LISA-EXPORT-003")
  expect_error(export_lisa_report(root, tempfile(), name = "bad name", zip = FALSE), "LISA-EXPORT-001")
  cat("tampered", file = file.path(root, fx$deep), append = TRUE)
  expect_error(export_lisa_report(root, tempfile(), zip = FALSE), "LISA-EXPORT-005")
  expect_error(export_lisa_report(withr::local_tempdir("empty-"), tempfile(), zip = FALSE), "LISA-EXPORT-002")
})

test_that("export detects a page link to a file outside the shareable report", {
  root <- withr::local_tempdir("export-run-")
  export_fixture(root)
  page <- file.path(root, "report_pages/qc.html")
  writeLines("<html><body><a href=\"../outputs/missing.tsv\">x</a></body></html>", page)
  manifest <- utils::read.delim(file.path(root, "shareable_report_manifest.tsv"))
  manifest$sha256[manifest$relative_path == "report_pages/qc.html"] <- lisaR:::lisa_sha256_file(page)
  utils::write.table(manifest, file.path(root, "shareable_report_manifest.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE)
  expect_error(export_lisa_report(root, tempfile(), max_path = 60L, zip = FALSE), "LISA-EXPORT-009")
})

test_that("export writes a ZIP that holds exactly the exported files", {
  skip_if(!nzchar(Sys.which("zip")) && !nzchar(Sys.getenv("R_ZIPCMD")), "no zip program")
  root <- withr::local_tempdir("export-run-")
  export_fixture(root)
  out <- file.path(withr::local_tempdir("export-dest-"), "share")
  result <- export_lisa_report(root, out, name = "Study", max_path = 60L)
  expect_true(file.exists(result$zip))
  listed <- utils::unzip(result$zip, list = TRUE)$Name
  listed <- listed[!grepl("/$", listed)]
  expect_setequal(listed, file.path("Study", list.files(file.path(out, "Study"), recursive = TRUE)))
})

test_that("pages warn when opened without their companion files", {
  html <- lisaR:::lisa_export_add_warning("<html><body><p>x</p></body></html>", "a/b/page.html")
  expect_match(html, "src='../../report_assets/lisa_export_check.png'", fixed = TRUE)
  expect_match(html, "Extract the complete ZIP archive first", fixed = TRUE)
  expect_match(html, "</div>\n<script>.*</script>\n</body></html>$")
})
