read_audit_vignette <- function(name) {
  read_vignette_source(name)
}

test_that("report guide verifies saved output before sharing", {
  text <- read_audit_vignette("read-explore-share")
  verify_at <- regexpr('verify_lisa_run("C:/lisa/first-report/out")', text, fixed = TRUE)
  gate_at <- regexpr("check$gate", text, fixed = TRUE)
  export_at <- regexpr("export_lisa_report(", text, fixed = TRUE)
  expect_gt(as.integer(verify_at), 0L)
  expect_gt(as.integer(gate_at), as.integer(verify_at))
  expect_gt(as.integer(export_at), as.integer(gate_at))
})

test_that("Riaz guide uses the prepared project and pinned resource contract", {
  config <- yaml::read_yaml(system.file("examples", "riaz-gse91061", "config",
                            "riaz-gse91061.yml", package = "lisaR", mustWork = TRUE))
  text <- read_audit_vignette("riaz-example")
  expect_match(text, "11_prepare_prepared_project.R", fixed = TRUE)
  expect_match(text, "09_run_lisa_example.R", fixed = TRUE)
  reference <- paste(unlist(tools::Rd_db("lisaR")[["lisa_configuration.Rd"]]),
                     collapse = "")
  expected <- c(dictionary_resource = "lisa_dictionary_core@1.0.0",
                term2gene_resource = "msigdb_term2gene@2026.1",
                category_map_resource = "lisa_category_map@1.0.0")
  for (field in names(expected)) {
    expect_identical(config$pipeline[[field]], expected[[field]])
    expect_match(reference, expected[[field]], fixed = TRUE)
  }

})

test_that("supercategory membership separates distinct sets from assignments", {
  root <- system.file("extdata", "semantic-catalog", package = "lisaR",
                      mustWork = TRUE)
  counts <- utils::read.delim(file.path(root, "semantic_supercategory_counts.tsv"),
                             stringsAsFactors = FALSE, check.names = FALSE)
  categories <- utils::read.delim(file.path(root, "semantic_category_catalog.tsv"),
                                 stringsAsFactors = FALSE, check.names = FALSE)
  expect_equal(nrow(counts), 42L)
  expect_false(anyDuplicated(paste(counts$universe, counts$macrogroup_id)) > 0L)
  expect_true(all(counts$core_distinct_gene_sets <= counts$core_member_assignments))
  # Independently audited overlapping memberships: summing category counts
  # gives 88/279, not the verified core union 59/252.
  pi3k <- counts[counts$macrogroup_id == "PI3K_AKT_MTOR", ]
  rtk <- counts[counts$macrogroup_id == "RTK_RAS_MAPK", ]
  expect_equal(pi3k$core_distinct_gene_sets, 59L)
  expect_equal(pi3k$core_member_assignments, 88L)
  expect_equal(rtk$core_distinct_gene_sets, 252L)
  expect_equal(rtk$core_member_assignments, 279L)
  text <- gsub("[[:space:]]+", " ", read_audit_vignette("how-lisar-summarises"))
  expect_match(text, "59 different gene sets but 88 category assignments", fixed = TRUE)
  dictionary <- utils::read.delim(system.file("extdata", "dictionaries",
    "lisa_dictionary_core_runtime_v1_0.tsv", package = "lisaR"),
    quote = "", check.names = FALSE)
  for (i in seq_len(nrow(counts))) {
    row <- counts[i, ]
    part <- categories[categories$universe == row$universe &
                         categories$macrogroup_id == row$macrogroup_id, ]
    expect_equal(row$category_count, nrow(part))
    expect_equal(row$core_member_assignments, sum(part$core_member_gene_sets))
    members <- dictionary[dictionary$universe == row$universe &
                            dictionary$category_id %in% part$category_id, ]
    expect_equal(row$core_distinct_gene_sets, length(unique(members$gene_set_id)))
    expect_equal(row$core_member_assignments, nrow(members))
  }
  expect_false(grepl("Verified coverage:", text, fixed = TRUE))
})

test_that("documented category deltas remain descriptive even with formal source DE", {
  how <- gsub("[[:space:]]+", " ", read_audit_vignette("how-lisar-summarises"))
  report <- gsub("[[:space:]]+", " ", read_audit_vignette("read-explore-share"))
  expect_match(how, "not a statistical test", fixed = TRUE)
  expect_match(how, "not been shown to", fixed = TRUE)
  expect_match(report, "not a statistical test", fixed = TRUE)
  expect_match(report, "belong to a gene", fixed = TRUE)
  expect_false(grepl("unless the (source|corresponding)", report))
})

test_that("resource guide distinguishes cache-only maps from enrichment", {
  text <- gsub("[[:space:]]+", " ", read_audit_vignette("dictionaries"))
  expect_match(text, "kegg_snapshot_id", fixed = TRUE)
  expect_match(text, "kegg_access_mode: cache_only", fixed = TRUE)
  expect_match(text, "does not download KEGG maps", fixed = TRUE)
  expect_match(text, "terms allow for your institution and purpose", fixed = TRUE)
  expect_match(text, "KEGG gene sets are still analysed", fixed = TRUE)
})
