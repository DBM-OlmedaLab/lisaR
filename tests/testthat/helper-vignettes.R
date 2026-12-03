vignette_source_path <- function(name) {
  filename <- paste0(name, ".Rmd")
  candidates <- c(
    system.file("doc", filename, package = "lisaR"),
    testthat::test_path("..", "..", "vignettes", filename)
  )
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) {
    stop("Vignette source is unavailable: ", filename, call. = FALSE)
  }
  candidates[[1L]]
}

read_vignette_source <- function(name) {
  paste(readLines(vignette_source_path(name), warn = FALSE), collapse = "\n")
}

# Parse eval=FALSE chunks too: purl may turn them into comments, which would
# conceal syntax errors in the examples the reader is expected to execute.
vignette_r_chunks <- function(name) {
  lines <- readLines(vignette_source_path(name), warn = FALSE)
  chunks <- list()
  inside <- FALSE
  code <- character()
  for (line in lines) {
    if (grepl("^```\\{r([ ,}]|$)", line)) {
      inside <- TRUE
      code <- character()
    } else if (inside && grepl("^```[[:space:]]*$", line)) {
      chunks[[length(chunks) + 1L]] <- paste(code, collapse = "\n")
      inside <- FALSE
    } else if (inside) {
      code <- c(code, line)
    }
  }
  if (inside) stop("Unclosed R chunk: ", name, call. = FALSE)
  chunks
}
