test_that("gene-set count legends span the observed range", {
  b <- lisaR:::lisa_count_size_breaks
  expect_identical(b(c(3, 376)), c(3, 100, 200, 300, 376))
  expect_identical(b(c(2, 6)), c(2, 3, 4, 5, 6))
  expect_identical(b(c(5, 5)), 5)
  expect_identical(b(c(0, 1)), 1)
  expect_identical(b(c(NA, 4)), numeric())
  expect_identical(b(numeric()), numeric())
})

test_that("no gene-set count legend keeps the old fixed breaks", {
  root <- system.file(package = "lisaR")
  scripts <- list.files(file.path(root, "scripts"), pattern = "[.]R$", full.names = TRUE)
  code <- unlist(lapply(scripts, readLines, warn = FALSE))
  expect_false(any(grepl("breaks = c(0, 1, 5, 10, 20)", code, fixed = TRUE)))
  fns <- list(lisaR:::plot_lisa_gsea_lollipop, lisaR:::plot_lisa_gsea_direction_lollipop,
    lisaR:::lisa_plot_support_lollipop, lisaR:::lisa_plot_hommel_support,
    lisaR:::plot_lisa_contrast_dumbbell)
  for (f in fns) {
    body_text <- paste(deparse(f), collapse = "\n")
    expect_true(grepl("lisa_count_size_breaks", body_text, fixed = TRUE))
    expect_false(grepl("c(0, 1, 5, 10, 20)", body_text, fixed = TRUE))
  }
})
