test_that("a private report folder and its sealed copy are verified together", {
  out <- file.path(withr::local_tempdir(), "results")
  tx <- lisaR:::lisa_transaction_begin(out, lisa_test_run_contract(), report_folder = TRUE)
  writeLines('<html><head></head><body><strong>Sharing this report</strong><a href="x.tsv">Caf\u00e9</a></body></html>',
             file.path(tx$staging_dir, "report_index.html"), useBytes = TRUE)
  writeLines("test", file.path(tx$staging_dir, "x.tsv"))
  expect_false(dir.exists(out))
  result <- lisaR:::lisa_transaction_promote(tx)
  out <- result$output_dir
  inner <- file.path(out, "run")
  expect_setequal(list.files(out, all.files = TRUE, no.. = TRUE), c("report_index.html", "run"))
  expect_identical(lisaR:::lisa_run_contents(out), inner)
  expect_identical(lisaR:::lisa_run_contents(inner), inner)
  expect_identical(lisaR:::lisa_run_boundary(inner), out)
  expect_identical(verify_lisa_run(out)$gate, "PASS")
  expect_identical(verify_lisa_run(inner)$gate, "PASS")
  expect_error(lisa_explore_open(out, file.path(out, "workspace")), "LISA-EXPLORE-011")
  expect_false(dir.exists(file.path(out, "workspace")))
  root_index <- file.path(out, "report_index.html")
  original <- readBin(root_index, "raw", n = file.size(root_index))
  expect_match(rawToChar(original), '<base href="run/report_index.html">', fixed = TRUE)
  expect_match(rawToChar(original), "Private run", fixed = TRUE)
  writeLines("tampered", root_index)
  expect_true("report_index_mismatch" %in% verify_lisa_run(out)$findings)
  expect_error(lisaR:::lisa_run_contents(out), "LISA-RUN-REPORT-003")
  writeBin(original, root_index)
  writeLines("hidden", file.path(out, ".extra"))
  expect_true("unexpected_report_root_contents" %in% verify_lisa_run(out)$findings)
  file.remove(file.path(out, ".extra"))
  expect_identical(verify_lisa_run(out)$gate, "PASS")
  writeLines("tampered", file.path(inner, "x.tsv"))
  expect_identical(verify_lisa_run(out)$gate, "FAIL")
})

test_that("an absent overview can never be promoted as a report folder", {
  out <- file.path(withr::local_tempdir(), "results")
  tx <- lisaR:::lisa_transaction_begin(out, lisa_test_run_contract(), report_folder = TRUE)
  on.exit(lisaR:::lisa_transaction_abort(tx), add = TRUE)
  expect_error(lisaR:::lisa_transaction_promote(tx), "LISA-RUN-REPORT-002")
  expect_false(file.exists(out))
})

test_that("report path limits include support folders and surrogate pairs", {
  for (delta in -1:1) {
    rel <- paste0("run/", strrep("a", 194 + delta), "\U0001F9EC")
    full <- paste0("D:/", strrep("b", 36), "/", rel)
    expect_equal(lisaR:::lisa_path_utf16_length(rel), 200 + delta)
    expect_equal(lisaR:::lisa_path_utf16_length(full), 240 + delta)
    if (delta > 0) {
      expect_error(lisaR:::lisa_assert_report_paths(rel), "LISA-PATH-003")
      expect_error(lisaR:::lisa_assert_portable_path(full, windows = TRUE), "LISA-PATH-001")
    } else {
      expect_invisible(lisaR:::lisa_assert_report_paths(rel))
      expect_invisible(lisaR:::lisa_assert_portable_path(full, windows = TRUE))
    }
  }
})

test_that("a workspace binds the result name and sealed manifest, not just run/", {
  work <- withr::local_tempdir()
  make_run <- function(tag) {
    out <- file.path(work, tag, "results")
    tx <- lisaR:::lisa_transaction_begin(out, lisa_test_run_contract(), report_folder = TRUE)
    writeLines(paste0("<html><head></head><body>", tag, "</body></html>"),
               file.path(tx$staging_dir, "report_index.html"))
    lisaR:::lisa_transaction_promote(tx)$output_dir
  }
  a <- make_run("a")
  b <- make_run("b")
  root <- file.path(work, "workspace")
  ws <- lisa_explore_open(a, root)
  expect_identical(lisa_explore_open(a, root)$source_manifest_hash, ws$source_manifest_hash)
  expect_error(lisa_explore_open(b, root), "LISA-EXPLORE-013")
  bad <- file.path(a, "sibling", "child")
  expect_error(lisaR:::lisa_explore_export_destination(ws, bad), "LISA-EXPLORE-030")
  expect_error(lisa_explore_open(a, bad), "LISA-EXPLORE-011")
  expect_false(dir.exists(dirname(bad)))
  expect_identical(verify_lisa_run(a)$gate, "PASS")
})
