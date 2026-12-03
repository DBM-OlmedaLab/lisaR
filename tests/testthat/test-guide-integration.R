test_that("the nine reader guides have a stable ordered index", {
  guides <- c("get-started", "riaz-example", "cptac-example",
              "your-own-results", "read-explore-share", "how-lisar-summarises",
              "dictionaries", "troubleshooting", "licence-citation")
  for (i in seq_along(guides)) {
    text <- read_vignette_source(guides[[i]])
    expect_match(text, paste0("VignetteIndexEntry{", i, ". "), fixed = TRUE)
    expect_false(grepl("troubleshooting-new.html", text, fixed = TRUE))
    targets <- regmatches(text, gregexpr("(?<=\\]\\()[^)]*", text, perl = TRUE))[[1L]]
    local <- targets[!grepl("^(https?://|mailto:|#)", targets)]
    local <- sub("[?#].*$", "", local)
    html <- local[grepl("[.]html$", local)]
    expect_true(all(sub("[.]html$", "", html) %in% guides))
  }
  installed <- tools::getVignetteInfo(package = "lisaR")
  if (nrow(installed)) {
    expect_equal(nrow(installed), 9L)
    expect_setequal(sub("[.]Rmd$", "", basename(installed[, "File"])), guides)
  }
})

test_that("installed vignette metadata contains exactly the new guides", {
  skip_if_not(file.exists(system.file("Meta", "package.rds", package = "lisaR")))
  info <- tools::getVignetteInfo(package = "lisaR")
  expect_equal(nrow(info), 9L)
  expect_identical(unname(info[, "Title"]), c(
    "1. Get started",
    "2. Riaz",
    "3. CPTAC",
    "4. Your own results",
    "5. Read, explore and share",
    "6. How lisaR summarises categories",
    "7. Dictionaries",
    "8. Troubleshooting",
    "9. Licence and citation"
  ))
})
