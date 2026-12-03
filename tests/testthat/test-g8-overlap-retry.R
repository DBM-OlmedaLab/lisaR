test_that("zero identifier overlap stops and low overlap counts matched genes", {
  de <- data.frame(symbol = c('ENSG001', 'ENSG002', 'ENSG003', 'ENSG004'),
                   log2FoldChange = 1:4, padj = .01)
  expect_error(lisaR:::lisa_preflight_de_table(de, 'transcriptomic/genomic',
    'full_de', duplicate_policy = 'error', resource_genes = c('TP53','STAT3','MYC','BRAF'),
    analysis_id = 'analysis_a'),
    'LISA-INPUT-001: Analysis analysis_a has 4 genes in the table and 0 matching.*ENSG001, ENSG002, ENSG003.*TP53, STAT3, MYC')
  de$symbol <- c('stat3', 'UNMATCHED1', 'UNMATCHED2', 'UNMATCHED3')
  expect_warning(result <- lisaR:::lisa_preflight_de_table(de, 'transcriptomic/genomic',
    'full_de', duplicate_policy = 'error', resource_genes = c('STAT3', 'TP53')),
    'LISA-SUFFICIENCY-002.*1 usable unique features')
  expect_identical(result$data, de)
})

# Mock the transport, not the retry loop: no test uses the network.
g8_download_fixture <- function() {
  contract <- lisaR:::lisa_msigdb_2026_1_term2gene_contract()
  contract$source_zip_bytes <- 4
  contract$source_zip_sha256 <- digest::digest(charToRaw('good'), algo='sha256', serialize=FALSE)
  contract
}

test_that('interrupted downloads use fresh files and succeed on the third attempt', {
  paths <- character()
  testthat::local_mocked_bindings(download.file = function(url, destfile, ...) {
    paths <<- c(paths, destfile)
    writeBin(charToRaw(if (length(paths) < 3) 'x' else 'good'), destfile)
    if (length(paths) < 3) stop('synthetic interruption')
    0L
  }, .package = 'utils')
  destination <- tempfile()
  on.exit(unlink(destination))
  file.create(destination) # Guarded writers reserve an empty staging file.
  lisaR:::lisa_msigdb_2026_1_download_file('mock', destination, g8_download_fixture())
  expect_length(paths, 3)
  expect_equal(length(unique(paths)), 3)
  expect_false(any(file.exists(paths)))
  expect_identical(readBin(destination, 'raw', 4), charToRaw('good'))
})

test_that('three failed transfers leave no partial file and report attempts', {
  paths <- character()
  testthat::local_mocked_bindings(download.file = function(url, destfile, ...) {
    paths <<- c(paths, destfile); writeBin(charToRaw('x'), destfile)
    stop('synthetic interruption')
  }, .package = 'utils')
  destination <- tempfile()
  expect_error(lisaR:::lisa_msigdb_2026_1_download_file('mock', destination, g8_download_fixture()),
    'LISA-RESOURCE-028.*synthetic interruption.*Attempts: 3')
  expect_length(paths, 3)
  expect_false(file.exists(destination))
  expect_false(any(file.exists(paths)))
})

test_that('silent incomplete transfers retry but a complete checksum mismatch does not', {
  calls <- 0L
  testthat::local_mocked_bindings(download.file = function(url, destfile, ...) {
    calls <<- calls + 1L; writeBin(charToRaw('x'), destfile); 0L
  }, .package = 'utils')
  destination <- tempfile()
  expect_error(lisaR:::lisa_msigdb_2026_1_download_file('mock', destination, g8_download_fixture()),
    'LISA-RESOURCE-028.*Attempts: 3')
  expect_equal(calls, 3L)
  calls <- 0L
  contract <- g8_download_fixture(); contract$source_zip_bytes <- 1
  expect_error(lisaR:::lisa_msigdb_2026_1_download_file('mock', destination, contract),
    'LISA-RESOURCE-028.*SHA-256')
  expect_equal(calls, 1L)
  expect_false(file.exists(destination))
})
