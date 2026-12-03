pa_readiness_fixture <- function() {
  root <- tempfile("lisa-readiness-")
  dir.create(root)
  input <- file.path(root, "de.tsv")
  matrix <- file.path(root, "matrix.tsv")
  writeLines("symbol\tlog2FC\tpadj\nA\t1\t0.01", input)
  writeLines("symbol\tsample_a\nA\t1", matrix)

  cache <- file.path(root, "cache")
  ids <- c(
    dictionary_resource = "fixture_dictionary",
    term2gene_resource = "fixture_term2gene",
    category_map_resource = "fixture_category_map"
  )
  artifacts <- c("dictionary.tsv", "term2gene.tsv", "category_map.tsv")
  schemas <- c("lisa_dictionary@2", "term2gene@1", "category_map@1")
  paths <- file.path(cache, ids, "1.0.0", artifacts)
  tables <- list(g2_dictionary(), g2_term2gene(), g2_category_map())
  for (i in seq_along(paths)) {
    g2_write_tsv(tables[[i]], paths[[i]])
  }
  registry <- data.frame(
    logical_id = unname(ids),
    version = "1.0.0",
    species = "Homo sapiens",
    modality = "transcriptomic/genomic",
    schema = schemas,
    sha256 = vapply(paths, lisaR:::lisa_sha256_file, character(1)),
    compatibility = "lisaR>=0.6.0",
    approved_origin = "local test fixture",
    artifact = artifacts,
    stringsAsFactors = FALSE
  )
  cfg <- list(
    pipeline = list(
      schema_version = "1.0.0",
      profile = "transcriptomic/genomic",
      evidence_mode = "full_de",
      output_dir = file.path(root, "results"),
      workers = 1L,
      dry_run = TRUE,
      dictionary_resource = paste0(ids[["dictionary_resource"]], "@1.0.0"),
      term2gene_resource = paste0(ids[["term2gene_resource"]], "@1.0.0"),
      category_map_resource = paste0(ids[["category_map_resource"]], "@1.0.0"),
      run_kegg_maps = FALSE,
      duplicate_policies = list(
        de_table_duplicate_policy = "error",
        matrix_duplicate_policy = "error",
        mapped_id_collision_policy = "error"
      )
    ),
    report = list(
      mode = "standard",
      formats = list(png = TRUE, svg = FALSE, pdf = FALSE),
      source_data = TRUE,
      recipes = FALSE
    ),
    collections = list("GOBP-C2"),
    single_de = list(list(
      analysis_id = "analysis_a",
      de_path = basename(input),
      expression_matrix_path = basename(matrix),
      matrix_feature_col = "symbol",
      species = "Homo sapiens",
      symbol_col = "symbol",
      logfc_col = "log2FC",
      padj_col = "padj"
    ))
  )
  config <- file.path(root, "study.json")
  jsonlite::write_json(cfg, config, auto_unbox = TRUE, pretty = TRUE)
  list(
    root = root, cache = cache, registry = registry, cfg = cfg,
    config = config, input = input, matrix = matrix
  )
}

# Regression coverage for additive 1.0.4 per-analysis options.
pa_fixture <- function() {
  f <- pa_readiness_fixture()
  f$registry$modality <- 'all'
  f$cfg$pipeline$profile <- 'global proteomic'
  f$cfg$pipeline$run_ora <- TRUE
  f$cfg$single_de[[1]]$profile <- 'global proteomic'
  f$cfg$single_de[[1]]$run_ora <- TRUE
  f$cfg$single_de[[2]] <- f$cfg$single_de[[1]]
  f$cfg$single_de[[2]]$analysis_id <- 'rna'
  f$cfg$single_de[[2]]$profile <- 'transcriptomic/genomic'
  f$cfg$single_de[[2]]$run_ora <- FALSE
  f$cfg$contrasts <- list(list(contrast_id='cross',analysis_a='analysis_a',analysis_b='rna'))
  f
}
pa_options <- function(f) list(lisaR.dictionary_registry=f$registry,
  lisaR.dictionary_cache_root=f$cache,lisaR.shared_dictionary_root=NULL)

test_that('mixed profiles validate and plan against an all-modality bundle', {
  f <- pa_fixture(); withr::local_options(pa_options(f)); withr::local_dir(f$root)
  v <- validate_lisa_config(f$cfg,strict=TRUE,check_files=TRUE)
  expect_true(v$execution_ready)
  expect_setequal(v$resources$checked_profile,c('global proteomic','transcriptomic/genomic'))
  expect_no_error(plan_lisa_outputs(f$cfg))
  note <- lisaR:::lisa_contrast_modality(v$resolved_config$contrast_index,v$resolved_config$de_index)
  expect_match(note,'Shared genes: 1')
  expect_match(note,'Cross-modality comparison: ranking metrics differ between layers; category profiles are compared descriptively.',fixed=TRUE)
})

test_that('legacy detailed contract config inputs resources retain 1.0.3 fixed values', {
  root <- tempfile(); dir.create(root)
  writeBin(charToRaw('pipeline: {}\n'),file.path(root,'study.yml'))
  p <- file.path(root,'de.tsv'); writeBin(charToRaw('symbol\tstat\nA\t1\n'),p)
  inputs <- data.frame(role='de_table',owner='a',basename='de.tsv',bytes=file.info(p)$size,sha256=lisaR:::lisa_sha256_file(p))
  resources <- data.frame(role='dictionary',resource_id='fixture@1',basename='de.tsv',species='Homo sapiens',modality='all',schema='lisa_dictionary@2',bytes=file.info(p)$size,sha256=lisaR:::lisa_sha256_file(p))
  code <- data.frame(role='r_code',portable_id='R/fixture.R',basename='fixture.R',bytes=file.info(p)$size,sha256=lisaR:::lisa_sha256_file(p))
  environment <- data.frame(component='runtime',name='R',version='fixed',platform='fixed',requirement='fixed')
  got <- lisaR:::lisa_run_contract(file.path(root,'study.yml'),input_inventory=inputs,resource_inventory=resources,code_inventory=code,effective_environment=environment)
  expect_identical(as.character(got[c('config','inputs','resources')]),c(
    'aa2759d5d5e9b6ebf758494d6aa611ca2d68efe9bf65edcadab0bcb7a32260be',
    '0f8f0cda52a9195fa61ce2112e500fba5f90871c9b6452d6578f93d3e8924c17',
    '092bbbd4dc9b591dc976a2f177f6a926c66a43b574d689deb0a3fc51ba625aa9'))
})

test_that('different exact-modality resources fail before calculation', {
  f <- pa_fixture()
  extra <- f$registry; extra$modality <- 'global proteomic'
  # Same registered ID, separate valid bytes selected by modality.
  extra$artifact <- paste0('protein_',extra$artifact)
  for (i in seq_len(nrow(extra))) {
    original <- file.path(f$cache,extra$logical_id[i],extra$version[i],f$registry$artifact[i])
    path <- file.path(dirname(original),extra$artifact[i]); file.copy(original,path)
    cat('\n',file=path,append=TRUE)
    extra$sha256[i] <- lisaR:::lisa_sha256_file(path)
  }
  f$registry$modality <- 'transcriptomic/genomic'; f$registry <- rbind(f$registry,extra)
  withr::local_options(pa_options(f)); withr::local_dir(f$root)
  index <- lisaR:::lisa_resolve_config(f$cfg)$de_index
  expect_error(lisaR:::lisa_resolve_analysis_resources(f$cfg$pipeline,index,'Homo sapiens'),
    'LISA-RESOURCE-031.*analysis_a.*global proteomic.*rna.*transcriptomic/genomic.*not be comparable')
})

test_that('missing resources name the affected analysis', {
  f <- pa_fixture(); f$registry$modality <- 'global proteomic'
  withr::local_options(pa_options(f)); withr::local_dir(f$root)
  v <- validate_lisa_config(f$cfg,check_files=TRUE)
  expect_false(v$execution_ready)
  expect_true(any(grepl('analyses: rna',v$resources$message)))
})

test_that('sufficiency follows each analysis modality', {
  expect_match(lisaR:::lisa_sufficiency_messages('global proteomic',900),'LISA-SUFFICIENCY-001.*global proteomic')
  expect_match(lisaR:::lisa_sufficiency_messages('transcriptomic/genomic',900),'LISA-SUFFICIENCY-002.*transcriptomic/genomic')
})

test_that('ORA required artifacts follow each analysis switch', {
  f <- pa_fixture(); withr::local_dir(f$root)
  index <- lisaR:::lisa_resolve_config(f$cfg)$de_index
  reg <- lisaR:::lisa_collection_registry('GOBP-C2')
  x <- lisaR:::lisa_expected_artifacts(index,NULL,reg,f$root,run_ora=TRUE)
  ora <- x[x$stage=='single_de_ora',]
  expect_identical(ora$expectation,c('required','optional'))
  expect_true(lisaR:::lisa_analysis_ora(index[1,,drop=FALSE]))
  expect_false(lisaR:::lisa_analysis_ora(index[2,,drop=FALSE]))
})

test_that('new analysis fields are strictly validated', {
  f <- pa_fixture(); withr::local_dir(f$root)
  for (v in list('invalid',1,TRUE)) {
    cfg <- f$cfg; cfg$single_de[[2]]$profile <- v
    expect_error(validate_lisa_config(cfg,check_files=FALSE),'LISA-CONFIG-002')
  }
  for (v in list('true',1,'no')) {
    cfg <- f$cfg; cfg$single_de[[2]]$run_ora <- v
    expect_error(validate_lisa_config(cfg,check_files=FALSE),'LISA-CONFIG-BOOL-001')
  }
})

test_that('metadata records effective profile and ORA for every analysis', {
  f <- pa_fixture(); withr::local_dir(f$root)
  index <- lisaR:::lisa_resolve_config(f$cfg)$de_index
  x <- lisaR:::lisa_analysis_metadata(index)
  expect_identical(x$value,c('global proteomic','TRUE','transcriptomic/genomic','FALSE'))
  cfg <- f$cfg; cfg$single_de <- cfg$single_de[1]; cfg$contrasts <- NULL
  cfg$single_de[[1]]$profile <- cfg$single_de[[1]]$run_ora <- NULL
  a <- lisaR:::lisa_resolve_config(cfg)
  cfg$single_de[[1]]$profile <- cfg$pipeline$profile
  cfg$single_de[[1]]$run_ora <- cfg$pipeline$run_ora
  expect_identical(lisaR:::lisa_resolve_config(cfg)$cfg,a$cfg)
})

test_that('single-DE tasks pass ORA and plots only to the requesting analysis', {
  f <- pa_fixture(); withr::local_dir(f$root)
  index <- lisaR:::lisa_resolve_config(f$cfg)$de_index
  seen <- list()
  testthat::local_mocked_bindings(run_LISA_DE=function(comparison_name, run_ora, plots, ...) {
    seen[[comparison_name]] <<- list(ora=run_ora,plots=plots)
    list(status='completed')
  },.package='lisaR')
  registry <- lisaR:::lisa_collection_registry('GOBP-C2')
  out <- file.path(f$root,'tasks'); dir.create(out)
  x <- lisaR:::run_lisa_pipeline_single_de(index,registry,f$root,out,
    term2gene='',dictionary_path='',category_map_path='',lisa_project_root=NULL,
    lisa_dictionary='core',file_label_prefix='semantic',plot_formats=character(),
    export_formats='tsv',workers=1L)
  expect_true(all(x$status=='completed'))
  expect_true(seen$analysis_a$ora)
  expect_false(seen$rna$ora)
  expect_true('barplot' %in% seen$analysis_a$plots)
  expect_false('barplot' %in% seen$rna$plots)
})
