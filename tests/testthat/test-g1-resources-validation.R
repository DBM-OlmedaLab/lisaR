g1_config <- function() {
  list(pipeline = list(schema_version = '1.0.0', profile = 'targeted',
    evidence_mode = 'rank_only', output_dir = 'results/g1',
    duplicate_policies = list(de_table_duplicate_policy = 'error',
      matrix_duplicate_policy = 'error', mapped_id_collision_policy = 'error')),
    collections = list('GOBP-C2'), single_de = list(list(analysis_id = 'g1',
      de_path = 'not-read.tsv', species = 'Homo sapiens')))
}

test_that('TERM2GENE alone resolves bundled dictionary and category map', {
  withr::local_options(list(lisaR.dictionary_registry = NULL,
    lisaR.dictionary_cache_root = tempfile(), lisaR.shared_dictionary_root = NULL))
  for (species in 'Homo sapiens') {
    for (tier in c('core', 'expanded')) {
      got <- lisaR:::lisa_resolve_low_level_resource_paths(species, tier,
        'GOBP-C2', term2gene_path = 'own-memberships.tsv')
      expect_identical(got$term2gene_path, 'own-memberships.tsv')
      expect_true(file.exists(got$lisa_dictionary_path))
      expect_true(file.exists(got$category_map_path))
      expect_true(got$registered_category_map)
      refs <- lisaR:::lisa_select_pipeline_resource_references(list(lisa_dictionary = tier))
      for (key in c('dictionary_resource', 'category_map_resource')) {
        ref <- refs$references[[key]]
        expected <- lisaR:::lisa_resolve_dictionary_resource(ref$logical_id,
          ref$version, species, modality = 'transcriptomic/genomic')$path
        path <- if (key == 'dictionary_resource') got$lisa_dictionary_path else got$category_map_path
        expect_identical(path, expected)
      }
    }
  }
  for (args in list(list(lisa_dictionary_path = 'dict'),
    list(category_map_path = 'map'), list(lisa_dictionary_path = 'dict', term2gene_path = 't2g'),
    list(category_map_path = 'map', term2gene_path = 't2g'))) {
    expect_error(do.call(lisaR:::lisa_resolve_low_level_resource_paths,
      c(list(species = 'Homo sapiens', lisa_dictionary = 'core', universes = 'GOBP-C2'), args)),
      'LISA-RESOURCE-027')
  }
})

test_that('all low-level public entrypoints accept TERM2GENE alone', {
  testthat::local_mocked_bindings(resolve_lisa_term2gene = function(project_root,
    term2gene_path, msigdb_mode, species, verbose) {
      expect_identical(term2gene_path, 'own-memberships.tsv')
      stop('G1 reached memberships reader', call. = FALSE)
    }, .package = 'lisaR')
  de <- data.frame(symbol = c('A', 'B'), stat = c(1, -1))
  for (f in list(run_lisa_de, lisaR:::run_LISA_DE)) {
    expect_error(f(input = de, output_dir = tempfile(), universes = 'GOBP-C2',
      term2gene_path = 'own-memberships.tsv'), 'G1 reached memberships reader')
  }
})

test_that('configuration rejects unsupported sufficiency actions before file reads', {
  for (value in list('invalid', '', NA_character_, c('warn', 'invalid'), FALSE)) {
    cfg <- g1_config(); cfg$pipeline$sufficiency_action <- value
    expect_error(validate_lisa_config(cfg, check_files = FALSE), 'unsupported sufficiency action')
  }
  for (value in c('warn', 'error', 'ignore_with_reason')) {
    cfg <- g1_config(); cfg$pipeline$sufficiency_action <- value
    cfg$pipeline$sufficiency_ignore_reason <- 'Investigator-reviewed targeted assay'
    expect_true(validate_lisa_config(cfg, check_files = FALSE)$structural_valid)
  }
})

test_that('msigdbr argument selection supports old and current formals without retrying errors', {
  skip_if_not_installed('msigdbr')
  out <- tempfile(fileext = '.tsv')
  rows <- data.frame(gs_collection = 'C5', gs_subcollection = 'GO:BP',
    gs_name = 'SET', gs_exact_source = 'GO:1', gene_symbol = 'A')
  calls <- 0L
  testthat::local_mocked_bindings(msigdbr = function(db_species, species, category) {
    calls <<- calls + 1L
    expect_identical(category, 'C5'); rows
  }, .package = 'msigdbr')
  lisaR:::export_lisa_msigdb_term2gene(out, 'HS', 'Homo sapiens', 'C5', 'human', FALSE)
  expect_identical(calls, 1L)
  testthat::local_mocked_bindings(msigdbr = function(db_species, species, collection, category) {
    calls <<- calls + 1L
    expect_true(missing(category)); expect_identical(collection, 'C5'); rows
  }, .package = 'msigdbr')
  expect_warning(lisaR:::export_lisa_msigdb_term2gene(out, 'HS', 'Homo sapiens', 'C5', 'human', FALSE), NA)
  calls <- 0L
  testthat::local_mocked_bindings(msigdbr = function(db_species, species, collection, category) {
    calls <<- calls + 1L
    if (!missing(category)) stop('masked original error')
    stop('original fetch error')
  }, .package = 'msigdbr')
  expect_error(lisaR:::export_lisa_msigdb_term2gene(out, 'HS', 'Homo sapiens', 'C5', 'human', FALSE), 'original fetch error')
  expect_identical(calls, 1L)
})


test_that('configuration rejects unsupported analysis species before file reads', {
  cfg <- g1_config(); cfg$single_de[[1]]$species <- 'INVALID'
  expect_error(validate_lisa_config(cfg, check_files = FALSE), 'LISA-SPECIES-001')
  for (species in c('Homo sapiens', 'Mus musculus')) {
    cfg$single_de[[1]]$species <- species
    expect_true(validate_lisa_config(cfg, check_files = FALSE)$structural_valid)
  }
})
