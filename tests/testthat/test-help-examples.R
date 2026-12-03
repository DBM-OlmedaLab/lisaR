# pkgload's source namespace has no installed help database. Read the source
# man pages during test_local(), and use the installed DB under R CMD check.
help_example_db <- function() {
  root <- Sys.getenv("LISAR_G3_SOURCE", test_path("..", ".."))
  files <- list.files(file.path(root, "man"), pattern = "[.]Rd$", full.names = TRUE)
  if (length(files)) return(stats::setNames(lapply(files, tools::parse_Rd), basename(files)))
  tools::Rd_db("lisaR")
}

# Documentation contracts are tested against the installed help, not a second
# handwritten example. Execution of all examples is also covered by R CMD check.
test_that("every help page has an unattended example or a genuine interactive example", {
  rd <- help_example_db()
  expect_length(rd, 35L)
  expect_true(all(c("lisa_configuration.Rd", "lisaR-package.Rd") %in% names(rd)))
  for (topic in names(rd)) {
    example <- Filter(function(x) identical(attr(x, "Rd_tag"), "\\examples"), rd[[topic]])
    expect_equal(length(example), 1L, info = topic)
    if (!length(example)) next
    code <- paste(as.character(example[[1L]]), collapse = "")
    expect_false(grepl("interactive()", code, fixed = TRUE), info = topic)
    if (!topic %in% c("explore_lisa_run.Rd", "install_lisa_resource.Rd")) {
      expect_false(grepl("\\dontrun", code, fixed = TRUE), info = topic)
    }
  }
})

test_that("contrast example selects one collection for each analysis", {
  rd <- help_example_db()[["run_lisa_contrast.Rd"]]
  file <- tempfile(fileext = ".R")
  tools::Rd2ex(rd, out = file)
  code <- readLines(file, warn = FALSE)
  parsed <- parse(text = code)
  find_call <- function(x) {
    if (is.call(x) && identical(x[[1L]], as.name("run_lisa_contrast"))) return(list(x))
    if (is.recursive(x)) return(unlist(lapply(as.list(x), find_call), recursive = FALSE))
    list()
  }
  calls <- unlist(lapply(as.list(parsed), find_call), recursive = FALSE)
  expect_length(calls, 1L)
  analyses <- expand.grid(analysis_id = c("response_a", "response_b"),
                          collection = c("GOBP-C2", "GOMF", "GOCC", "PATHWAYS"))
  analyses$output_dir <- paste(analyses$analysis_id, analyses$collection, sep = "/")
  if (length(calls)) {
    for (arg in c("contrast_a", "contrast_b")) {
      selected <- eval(calls[[1L]][[arg]])
      expect_equal(length(selected), 1L, info = arg)
      expect_true(endsWith(selected, "/GOBP-C2"), info = arg)
    }
  }
})

test_that("repository workflows obtain their release version from DESCRIPTION", {
  root <- Sys.getenv("LISAR_G3_SOURCE", test_path("..", ".."))
  paths <- file.path(root, ".github", "workflows",
                     c("R-CMD-check.yaml", "release-check.yaml"))
  skip_if_not(all(file.exists(paths)), "GitHub workflows are excluded from installed package")
  native <- paste(readLines(paths[[1L]], warn = FALSE), collapse = "\n")
  release <- paste(readLines(paths[[2L]], warn = FALSE), collapse = "\n")
  expect_false(grepl("1.0.2", native, fixed = TRUE))
  expect_false(grepl("1.0.2", release, fixed = TRUE))
  expect_match(native, 'read.dcf("DESCRIPTION")[1, "Version"]', fixed = TRUE)
  expect_match(release, "f'version: {version}'", fixed = TRUE)
  # Future releases must use the same comparison without modifying YAML.
  expression <- 'as.character(packageVersion("lisaR"))==read.dcf("DESCRIPTION")[1, "Version"]'
  expect_match(native, expression, fixed = TRUE)
})
