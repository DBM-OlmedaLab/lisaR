# PNG files of a run must not depend on what the session drew before, and a run
# must not change what the session draws afterwards. All inputs are synthetic.

# One fresh R process per history, so the result does not depend on the order
# of the test files. `history` is "cold" or "warm" (a 72 dpi figure comes first).
png_session_run <- function(history) {
  folder <- tempfile("lisa-png-session-")
  dir.create(folder)
  script <- file.path(folder, "run.R")
  writeLines(c(
    "args <- commandArgs(trailingOnly = TRUE)",
    ".libPaths(readRDS(args[[1L]]))",
    "setwd(args[[2L]])",
    "user_figure <- function(path) {",
    "  plot <- ggplot2::ggplot(data.frame(x = 1:4, y = 1:4), ggplot2::aes(x, y)) +",
    "    ggplot2::geom_point() + ggplot2::theme_bw(base_size = 10) +",
    "    ggplot2::labs(title = 'Gene sets', subtitle = 'Synthetic', caption = 'gjpqy')",
    "  ggplot2::ggsave(path, plot, width = 5, height = 4, dpi = 72, device = 'png')",
    "}",
    "if (args[[3L]] == 'warm') user_figure('before.png')",
    "resource <- function(file) system.file('extdata', 'quick-start', file,",
    "  package = 'lisaR', mustWork = TRUE)",
    "de <- utils::read.delim(system.file('examples', 'quick-start', 'data', 'de_a.tsv',",
    "  package = 'lisaR', mustWork = TRUE))",
    "set.seed(1729)",
    "invisible(lisaR::run_lisa_de(input = de, output_dir = file.path(getwd(), 'run'),",
    "  comparison_name = 'check', universes = 'GOBP-C2', lisa_dictionary = 'sample',",
    "  term2gene_path = resource('example_term2gene_v2_1.tsv'),",
    "  lisa_dictionary_path = resource('example_dictionary_v3_0.tsv'),",
    "  category_map_path = resource('example_category_map_v1_1.tsv'),",
    "  export_formats = 'tsv', outputs = c('tables', 'qc', 'plots'),",
    "  plot_formats = 'png', verbose = FALSE))",
    "user_figure('after.png')"
  ), script)
  libraries <- file.path(folder, "libraries.rds")
  saveRDS(.libPaths(), libraries)
  log <- file.path(folder, "log")
  rscript <- file.path(R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(rscript, c("--vanilla", shQuote(script), shQuote(libraries),
    shQuote(folder), history), stdout = log, stderr = log)
  expect_identical(status, 0L, info = paste(readLines(log, warn = FALSE), collapse = "\n"))
  files <- sort(list.files(folder, "[.]png$", recursive = TRUE))
  vapply(stats::setNames(file.path(folder, files), files), digest::digest,
    character(1), algo = "sha256", file = TRUE)
}

test_that("an earlier figure and run_lisa_de() do not change each other's PNG files", {
  cold <- png_session_run("cold")
  warm <- png_session_run("warm")
  figures <- grep("^run/", names(cold), value = TRUE)
  expect_gt(length(figures), 0L)
  expect_identical(warm[figures], cold[figures])
  # The figure of the user is the same before the run and after it.
  expect_identical(warm[["after.png"]], warm[["before.png"]])
  expect_identical(cold[["after.png"]], warm[["before.png"]])
})

# Text measures that this ggplot2 keeps, as plain text. NULL if it keeps none.
png_session_measures <- function(devices = "png|PNG|agg_png|quartz_off_screen",
                                 invert = FALSE) {
  cache <- get0("descent_cache", envir = asNamespace("ggplot2"), inherits = FALSE)
  if (!is.environment(cache)) return(NULL)
  keys <- grep(paste0("^(", devices, "):"), ls(cache, all.names = TRUE),
    value = TRUE, invert = invert)
  vapply(stats::setNames(keys, keys), function(key) {
    paste(format(as.numeric(cache[[key]]), digits = 17), collapse = " ")
  }, character(1))
}

png_session_draw <- function(size, dpi, device = "png") {
  path <- tempfile(fileext = paste0(".", device))
  on.exit(unlink(path), add = TRUE)
  plot <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + ggplot2::theme_bw(base_size = size)
  ggplot2::ggsave(path, plot, width = 4, height = 3, dpi = dpi, device = device)
}

test_that("each public run function returns the session's text measures, also after an error", {
  # Sizes that no other figure uses, so the test does not depend on the session.
  png_session_draw(10.37, 72)
  if (!length(png_session_measures())) skip("This ggplot2 keeps no PNG text measures.")
  fail <- FALSE
  inside <- NULL
  engine <- function(...) {
    inside <<- png_session_measures()
    png_session_draw(10.37, 300)
    png_session_draw(11.41, 300)
    png_session_draw(12.43, 300, "pdf")
    if (fail) stop("synthetic failure")
    "finished"
  }
  testthat::local_mocked_bindings(
    lisa_run_from_simple_arguments = engine, run_LISA_DE = engine,
    run_LISA_contrast = engine, .package = "lisaR"
  )
  calls <- list(
    function() lisaR::run_lisa(de = "synthetic"),
    function() lisaR::run_lisa_de("synthetic", tempfile()),
    function() lisaR::run_lisa_contrast("a", "b", tempfile())
  )
  png_before <- png_session_measures()
  other_before <- png_session_measures(invert = TRUE)
  devices <- grDevices::dev.list()
  for (call in calls) for (fail in c(FALSE, TRUE)) {
    inside <- NULL
    if (fail) expect_error(call(), "synthetic failure") else {
      expect_identical(call(), "finished")
    }
    expect_length(inside, 0L)
    expect_identical(png_session_measures(), png_before)
    # Measures of other devices are neither removed nor changed.
    other <- png_session_measures(invert = TRUE)
    expect_identical(other[names(other_before)], other_before)
    expect_identical(grDevices::dev.list(), devices)
  }
})

test_that("a ggplot2 store that is absent or has another form is left alone", {
  size <- grid::unit(1, "inches")
  holder <- function(cache) list2env(list(descent_cache = cache), parent = emptyenv())
  store <- function(...) list2env(list(...), parent = emptyenv())
  usable <- lisaR:::lisa_png_text_cache(
    holder(store("png:::10:" = size, "pdf:::10:" = size, "Cairo:::10:" = size))
  )
  expect_identical(usable$keys, "png:::10:")

  locked <- store("png:::10:" = size)
  lockEnvironment(locked)
  locked_entry <- store("png:::10:" = size)
  lockBinding("png:::10:", locked_entry)
  touched <- FALSE
  active_entry <- store()
  makeActiveBinding("png:::10:", function(value) { touched <<- TRUE; size }, active_entry)
  active_store <- new.env(parent = emptyenv())
  makeActiveBinding("descent_cache", function(value) { touched <<- TRUE; store() }, active_store)
  others <- list(
    new.env(parent = emptyenv()), holder(NULL), holder(list("png:::10:" = size)),
    holder(locked), holder(locked_entry), holder(active_entry), active_store,
    holder(store("png:::10:" = "another form"))
  )
  for (other in others) expect_null(lisaR:::lisa_png_text_cache(other))
  expect_false(touched)

  before <- png_session_measures()
  testthat::local_mocked_bindings(
    lisa_png_text_cache = function(...) NULL, .package = "lisaR"
  )
  metrics <- lisaR:::lisa_png_text_metrics()
  expect_no_error(metrics$isolate())
  expect_no_error(metrics$restore())
  expect_identical(png_session_measures(), before)
})
