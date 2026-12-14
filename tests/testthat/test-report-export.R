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
  expect_true(all(lisaR:::lisa_path_utf16_length(file.path("Study", files)) <= 60L))
  expect_identical(list.files(report, all.files = FALSE), c("files", "report_index.html"))
  expect_true(all(files == "report_index.html" | startsWith(files, "files/")))
  expect_false(any(c(fx$deep, fx$figure) %in% files))
  expect_equal(result$relocated, 3L)
  map <- utils::read.delim(file.path(report, "files/report_export_map.tsv"))
  new_deep <- map$exported_path[map$original_path == fx$deep]
  new_figure <- map$exported_path[map$original_path == fx$figure]
  expect_match(new_deep, "^files/x/[0-9a-f]{10}_.*\\.tsv$")
  index <- paste(readLines(file.path(report, "report_index.html"), warn = FALSE), collapse = "\n")
  expect_true(grepl(paste0("href=\"", new_deep, "\""), index, fixed = TRUE))
  expect_true(grepl(paste0("\"href\":\"", new_figure, "\""), index, fixed = TRUE))
  expect_true(grepl("https://example.org/x.html", index, fixed = TRUE))
  qc <- paste(readLines(file.path(report, "files/report_pages/qc.html"), warn = FALSE), collapse = "\n")
  expect_true(grepl(paste0("../x/", basename(new_deep)), qc, fixed = TRUE))
  expect_true(grepl("href=\"../../report_index.html\"", qc, fixed = TRUE))
  expect_true(grepl("outputs/not_shared/run.json", qc, fixed = TRUE))
  expect_true(grepl("src='../report_assets/lisa_export_check.png'", qc, fixed = TRUE))
  json <- readLines(file.path(report, "files/report_pages/data.json"), warn = FALSE)
  expect_true(grepl(new_deep, json, fixed = TRUE))
  expect_true(grepl("\"n\":0.25", json, fixed = TRUE))
  tsv <- readLines(file.path(report, "files/report_files/index.tsv"), warn = FALSE)
  expect_identical(tsv[[2L]], paste0(new_deep, "\t1.5"))
  # The moved recipe refers to its moved source table in its own folder.
  recipe <- readLines(file.path(report, map$exported_path[map$original_path == fx$recipe]), warn = FALSE)
  expect_true(grepl(basename(new_deep), recipe, fixed = TRUE))
  # Science is copied byte for byte.
  expect_identical(readLines(file.path(report, new_deep)), c("gene\tNES", "FABP5\t1.25"))
  expect_identical(readBin(file.path(report, new_figure), "raw", 10L),
    as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x00, 0x01)))
  manifest <- utils::read.delim(file.path(report, "files/shareable_report_manifest.tsv"))
  expect_setequal(manifest$relative_path, files)
  hashed <- manifest$integrity == "sha256"
  expect_identical(manifest$sha256[hashed], unname(vapply(file.path(report, manifest$relative_path[hashed]),
    lisaR:::lisa_sha256_file, character(1))))
  expect_true(file.exists(file.path(report, "files/README_FIRST.txt")))
  expect_true(file.exists(file.path(report, "files/report_export_map.tsv")))
  expect_equal(result$max_path_used,
    max(lisaR:::lisa_path_utf16_length(file.path("Study", files))))
})

test_that("export relocates dynamic contrast resources as one relative block", {
  root <- withr::local_tempdir("export-block-")
  out <- file.path(withr::local_tempdir("export-block-dest-"), "share")
  block <- paste(c("report_pages", "contrast_evidence",
    "response_separation_by_time_response_separation_by_time", "GOBP-C2"),
    collapse = "/")
  rel <- c("report_index.html",
    paste0(block, c("/index.html", "/figures/001_contrast_evidence.png",
      "/downloads/members.tsv", "/assets/view.js")))
  contents <- c(
    paste0("<html><body><a href=\"", block, "/index.html\">contrast</a></body></html>"),
    paste0("<html><body><img src=\"figures/001_contrast_evidence.png\">",
      "<a href=\"downloads/members.tsv\">download</a>",
      "<script src=\"assets/view.js\"></script></body></html>"),
    "not-a-real-png",
    "gene\\tvalue\\nA\\t1\\n",
    paste0("const figure_dir = \"figures/\"; ",
      "const figure_name = \"001_contrast_evidence.png\"; ",
      "const download_dir = \"downloads/\"; ",
      "const download_name = \"members.tsv\";"))
  for (i in seq_along(rel)) {
    path <- file.path(root, rel[[i]])
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(contents[[i]], path, useBytes = TRUE)
  }
  manifest <- data.frame(relative_path = rel, role = "page",
    bytes = vapply(file.path(root, rel), file.size, numeric(1L)),
    sha256 = vapply(file.path(root, rel), lisaR:::lisa_sha256_file, character(1L)),
    integrity = "sha256", stringsAsFactors = FALSE)
  manifest <- rbind(manifest, data.frame(relative_path = "shareable_report_manifest.tsv",
    role = "manifest", bytes = "SELF", sha256 = "SELF",
    integrity = "self-reference-not-hashed", stringsAsFactors = FALSE))
  utils::write.table(manifest, file.path(root, "shareable_report_manifest.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  result <- export_lisa_report(root, out, name = "Study", max_path = 80L, zip = FALSE)
  report <- file.path(out, "Study")
  map <- utils::read.delim(file.path(report, "files/report_export_map.tsv"),
    stringsAsFactors = FALSE)
  exported <- map$exported_path[match(rel, map$original_path)]
  block_new <- sub("/index.html$", "", exported[[2L]])
  expect_match(block_new, "^files/x/[0-9a-f]{10}$")
  suffix <- sub(paste0("^", block, "/"), "", rel[2:5])
  expect_identical(exported[2:5], paste0(block_new, "/", suffix))
  expect_true(all(map$relocated[2:5]))
  page <- paste(readLines(file.path(report, exported[[2L]]), warn = FALSE), collapse = "\n")
  expect_match(page, 'src="figures/001_contrast_evidence.png"', fixed = TRUE)
  expect_match(page, 'href="downloads/members.tsv"', fixed = TRUE)
  expect_match(page, 'src="assets/view.js"', fixed = TRUE)
  script <- paste(readLines(file.path(report, exported[[5L]]), warn = FALSE), collapse = "\n")
  expect_match(script, 'figure_dir = "figures/"', fixed = TRUE)
  expect_match(script, 'download_dir = "downloads/"', fixed = TRUE)
  index <- paste(readLines(file.path(report, "report_index.html"), warn = FALSE), collapse = "\n")
  expect_match(index, paste0("href=\"", exported[[2L]], "\""), fixed = TRUE)
  expect_lte(result$max_path_used, 80L)
})

test_that("export probe PNG has valid chunk lengths and CRCs", {
  png <- lisaR:::lisa_export_probe_png()
  expect_identical(png[seq_len(8L)],
    as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  hex <- function(x) paste(sprintf("%02x", as.integer(x)), collapse = "")
  be32 <- function(x) sum(as.double(as.integer(x)) * 256^(3:0))
  pos <- 9L
  types <- character()
  while (pos <= length(png)) {
    expect_lte(pos + 7L, length(png))
    n <- be32(png[pos:(pos + 3L)])
    type_start <- pos + 4L
    data_start <- pos + 8L
    data_end <- data_start + n - 1L
    crc_start <- data_end + 1L
    expect_lte(crc_start + 3L, length(png))
    type <- rawToChar(png[type_start:(type_start + 3L)])
    types <- c(types, type)
    expect_identical(hex(png[crc_start:(crc_start + 3L)]),
      digest::digest(png[type_start:data_end], algo = "crc32", serialize = FALSE))
    if (identical(type, "IDAT")) expect_identical(n, 10)
    pos <- crc_start + 4L
  }
  expect_identical(types, c("IHDR", "IDAT", "IEND"))
  expect_equal(pos, length(png) + 1L)
})

test_that("export rejects symlinks and destinations inside the source", {
  root <- withr::local_tempdir("export-run-")
  fx <- export_fixture(root)
  expect_error(export_lisa_report(root, file.path(root, "export"), zip = FALSE), "LISA-EXPORT-004")
  link <- file.path(root, "linked.tsv")
  skip_if_not(file.symlink(fx$deep, link), "symbolic links are unavailable")
  on.exit(unlink(link), add = TRUE)
  manifest <- utils::read.delim(file.path(root, "shareable_report_manifest.tsv"),
    stringsAsFactors = FALSE)
  manifest <- rbind(manifest, data.frame(
    relative_path = "linked.tsv", role = "asset", bytes = file.info(link)$size,
    sha256 = lisaR:::lisa_sha256_file(link), integrity = "sha256"))
  utils::write.table(manifest, file.path(root, "shareable_report_manifest.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  expect_error(export_lisa_report(root, tempfile(), zip = FALSE), "LISA-EXPORT-004")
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
  expect_match(html, "src='../../files/report_assets/lisa_export_check.png'", fixed = TRUE)
  expect_match(html, "Extract the complete ZIP archive first", fixed = TRUE)
  expect_match(html, "</div>\n<script>.*</script>\n</body></html>$")
})

test_that("a portable export accepts a sealed folder and a relative destination", {
  work <- withr::local_tempdir()
  withr::local_dir(work)
  tx <- lisaR:::lisa_transaction_begin(file.path(work, "result"),
                                      lisa_test_run_contract(), report_folder = TRUE)
  export_fixture(tx$staging_dir)
  page <- file.path(tx$staging_dir, "report_index.html")
  text <- readLines(page, warn = FALSE)
  writeLines(sub("<html>", "<html><head></head>", text, fixed = TRUE), page)
  path <- file.path(tx$staging_dir, "shareable_report_manifest.tsv")
  m <- utils::read.delim(path, stringsAsFactors = FALSE)
  idx <- m$relative_path == "report_index.html"
  m$sha256[idx] <- lisaR:::lisa_sha256_file(page)
  m$bytes[idx] <- as.character(file.size(page))
  utils::write.table(m, path, sep = "\t", quote = FALSE, row.names = FALSE)
  root <- lisaR:::lisa_transaction_promote(tx)$output_dir
  expect_error(export_lisa_report(root, "result/bad/out", zip = FALSE), "LISA-EXPORT-004")
  expect_error(export_lisa_report(file.path(root, "run"), "result/bad/out", zip = FALSE),
               "LISA-EXPORT-004")
  expect_false(dir.exists("result/bad"))
  expect_error(export_lisa_report(root, "new", name = "CON", zip = FALSE), "LISA-EXPORT-001")
  export <- export_lisa_report(root, "new/share", name = "Study", zip = FALSE)
  expect_true(file.exists(export$index))
  expect_setequal(list.files(export$report_dir), c("report_index.html", "files"))
  expect_identical(verify_lisa_run(root)$gate, "PASS")
  cat("\n", file = file.path(root, "run", "shareable_report_manifest.tsv"), append = TRUE)
  expect_error(export_lisa_report(root, "other", zip = FALSE), "LISA-EXPORT-005")
  expect_false(file.exists("other"))
})

test_that("shareable files must carry a real digest", {
  root <- withr::local_tempdir()
  export_fixture(root)
  path <- file.path(root, "shareable_report_manifest.tsv")
  m <- utils::read.delim(path, stringsAsFactors = FALSE)
  m$integrity[1L] <- "not-hashed"
  utils::write.table(m, path, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_error(export_lisa_report(root, tempfile(), zip = FALSE), "LISA-EXPORT-005")
})

test_that("a portable overview distinguishes both older and current sharing notices", {
  for (suffix in c("Copying this run folder directly does not work on Windows.",
                   "Keep the original run private.")) {
    page <- paste0("<body><strong>Sharing this report</strong><span>",
      "To open this report on another computer, create a portable copy with ",
      "lisaR::export_lisa_report() and extract the whole ZIP before opening ",
      "report_index.html. ", suffix, "</span><p>User label</p></body>")
    text <- lisaR:::lisa_export_add_warning(page, "report_index.html")
    expect_match(text, "<strong>Portable report</strong>", fixed = TRUE)
    expect_match(text, "<p>User label</p>", fixed = TRUE)
    expect_false(grepl("export_lisa_report()", text, fixed = TRUE))
  }
})

test_that("a local asset takes precedence over a moved top-level namesake", {
  root <- withr::local_tempdir()
  files <- c("report_index.html", "files/theme.css", "files/figure/index.html",
             "files/figure/theme.css", "files/figure/view.js")
  dir.create(file.path(root, "files", "figure"), recursive = TRUE)
  writeLines("<html></html>", file.path(root, files[1]))
  writeLines("body{color:red}", file.path(root, files[2]))
  writeLines('<link href="theme.css" rel="stylesheet">', file.path(root, files[3]))
  writeLines("body{color:blue}", file.path(root, files[4]))
  writeLines('const style = "theme.css";', file.path(root, files[5]))
  map <- data.frame(old = sub("^files/", "", files), new = files)
  expect_no_error(lisaR:::lisa_export_verify(root, files, map, 120L, "Study"))
  writeLines('<link href="../theme.css" rel="stylesheet">', file.path(root, files[3]))
  unlink(file.path(root, files[4]))
  expect_error(lisaR:::lisa_export_verify(root, files[-4L], map, 120L, "Study"),
               "LISA-EXPORT-010")
})
