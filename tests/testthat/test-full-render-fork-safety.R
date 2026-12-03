test_that("FULL native graphics stay in the owning process with several workers", {
  # Two independent native units must not fork after parent graphics have been
  # initialised. Capture execution identity without depending on installed fonts
  # or waiting forever on an inherited native mutex.
  root <- tempfile("full-fork-safety-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  units <- data.frame(unit_type = "single_de", analysis_id = "a",
    contrast_id = "", collection = c("GOCC", "GOMF"))
  testthat::local_mocked_bindings(
    lisa_extension_render_unit = function(unit, ...) {
      writeLines(as.character(Sys.getpid()),
        file.path(root, paste0(unit$collection, ".pid")))
    },
    lisa_extension_stage_files = function(...) invisible(TRUE),
    .package = "lisaR"
  )
  parent <- Sys.getpid()
  lisaR:::lisa_extension_render_units(list(units = units, source_run = root),
    root, root, root, NULL, workers = 2L)
  pids <- vapply(file.path(root, paste0(units$collection, ".pid")),
    function(path) as.integer(readLines(path)), integer(1))
  expect_identical(unname(pids), rep(parent, 2L))
})
