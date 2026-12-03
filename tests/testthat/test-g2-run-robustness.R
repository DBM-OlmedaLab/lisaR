g2_support_row <- function(n = 0L, d = NA_integer_) {
  data.frame(analysis_id='A', collection='GOCC', category_id='C',
    n_sets_evaluable=n, minimum_enriched_sets=d, category_p_adjusted=NA_real_,
    n_positive_NES=n, n_negative_NES=0L, n_zero_NES=0L, n_missing_NES=0L)
}

test_that('category support TSVs retain all-missing numeric types', {
  path <- tempfile(fileext='.tsv')
  for (reader in list(lisaR:::read_lisa_tsv, lisaR:::read_tsv_local,
      lisaR:::lisa_read_figure_source_tsv, lisaR:::lisa_scientific_report_read_tsv)) {
    lisaR:::lisa_write_inference_tsv(g2_support_row(), path)
    x <- reader(path)
    expect_type(x$minimum_enriched_sets, 'integer')
    expect_type(x$category_p_adjusted, 'double')
    expect_match(lisaR:::lisa_category_support_presentation(x)$support_label, 'Not evaluable')
    lisaR:::lisa_write_inference_tsv(g2_support_row(1L, 1L), path)
    expect_identical(lisaR:::lisa_category_support_presentation(reader(path))$support_grade, 'S5')
  }
  # Missing d is valid only for N=0, not an unevaluable member of N=1.
  expect_error(lisaR:::lisa_category_support_presentation(g2_support_row(1L)), 'integer counts')
})

test_that('TSV fields never introduce physical records or tab separators', {
  path <- tempfile(fileext='.tsv')
  x <- data.frame(comparison_subtitle=c('A\nB\tC\rD', NA),
    factor=factor(c('x\ny', 'z')), count=c(1L, 2L))
  for (writer in list(lisaR:::write_lisa_tsv, lisaR:::write_tsv_local,
      lisaR:::lisa_export_write_tsv, lisaR:::lisa_write_figure_source_tsv)) {
    writer(x, path)
    lines <- readLines(path)
    expect_length(lines, 3L)
    expect_true(length(unique(lengths(strsplit(lines, '\t', fixed=TRUE)))) == 1L)
    expect_false(any(grepl('\r', lines, fixed=TRUE)))
    expect_equal(nrow(utils::read.table(path, sep='\t', header=TRUE, quote='')), 2L)
  }
})

test_that('a concurrent directory appearing after the absent check is accepted', {
  parent <- normalizePath(tempfile('g2-race-'), winslash='/', mustWork=FALSE)
  real_exists <- lisaR:::lisa_path_entry_exists
  triggered <- FALSE
  testthat::local_mocked_bindings(lisa_path_entry_exists=function(path) {
    if (identical(path, parent) && !triggered) {
      triggered <<- TRUE
      dir.create(parent)
    }
    real_exists(path)
  }, .package='lisaR')
  expect_no_error(lisaR:::lisa_prepare_external_parent(parent, create=TRUE))
  expect_true(triggered)
  expect_true(dir.exists(parent))
  blocked <- tempfile(); file.create(blocked)
  expect_error(lisaR:::lisa_prepare_external_parent(blocked, create=TRUE), 'not a directory')
})

test_that('ranking QC records the unchanged effective fgsea eps in both modes', {
  fixture <- testthat::test_path('fixtures', 'ora-bh-family')
  for (perms in list(NULL, 100L)) {
    out <- tempfile('g2-eps-')
    suppressWarnings(lisaR:::run_LISA_DE(
      input=file.path(fixture, 'de.tsv'), input_type='de_table', output_dir=out,
      comparison_name='eps', lisa_dictionary='fixture',
      lisa_dictionary_path=file.path(fixture, 'dictionary.tsv'),
      term2gene_path=file.path(fixture, 'term2gene.tsv'),
      category_map_path=file.path(fixture, 'category_map.tsv'), universes='GOBP-C2',
      fgsea_eps=1e-9, fgsea_nperm=perms, run_gsea=FALSE, run_ora=FALSE,
      outputs=c('tables','qc'), plots=character(), export_formats='tsv',
      lisa_project_root=fixture, verbose=FALSE))
    qc <- lisaR:::read_lisa_tsv(file.path(out, 'qc', 'eps_ranking_qc.tsv'))
    expect_true('fgsea_eps' %in% names(qc))
    expect_equal(qc$fgsea_eps, 1e-9)
    expect_identical(qc$fgsea_mode, if (is.null(perms)) 'multilevel' else 'permutation')
  }
})
