contact_contrast_fixture <- function(side) {
  tab <- lisaR:::lisa_gene_contacts_tables()
  scope <- function(n, id = "C1") data.frame(scope_type = rep("category", n),
    scope_id = rep(id, n), direction = rep("positive", n))
  set <- if (side == "A") c("s1", "s2", "s3") else c("s1", "s2", "s4", "s5")
  module <- if (side == "A") c("M1", "M1", "M2") else c("M4", "M4", "M1", "M2")
  tab$modules <- cbind(scope(length(set)), data.frame(module_id = module, set_id = set))
  labels <- sort(unique(module), method = "radix")
  tab$module_labels <- cbind(scope(length(labels)), data.frame(module_id = labels, label = labels))
  assigned <- if (side == "A") c("C1", "C2", "C3") else c("C1", "C2", "C1", "C2")
  tab$assign <- data.frame(set_id = set, category_id = assigned, category_name = assigned,
    supercategory_id = "S", supercategory_name = "Supercategory")
  # A M1 matches B M4 perfectly by sets, but M1 by core (M2 ties).
  module_core <- if (side == "A") c("M1", "M1", "M1", "M2", "M2") else c("M4", "M4", "M1", "M2")
  core_genes <- if (side == "A") c("both", "a", "le", "z", "w") else c("b", "le", "both", "both")
  tab$core <- cbind(scope(length(core_genes)), data.frame(module_id = module_core, gene = core_genes,
    is_core = core_genes != "le"))
  tab$leading_edges <- data.frame(direction = "positive",
    set_id = if (side == "A") c("s1", "s1", "s2", "s1", "s3", "s3") else c("s1", "s2", "s4"),
    gene = if (side == "A") c("both", "both", "a", "le", "z", "w") else c("both", "b", "le"))
  gene <- unique(tab$leading_edges$gene)
  tab$genes <- data.frame(direction = "positive", gene = gene,
    gene_stat = seq_along(gene), n_sets_le = rep(1L, length(gene)))
  tab$scopes <- do.call(rbind, lapply(sort(unique(assigned)), function(id) {
    cbind(scope(1L, id), data.frame(n_measurable = 1L))
  }))
  tab$cells <- data.frame(view = "all", direction = "positive", category_a = "C1", category_b = "C2",
    status = "evaluated", na_reason = "", between_share = if (side == "A") 0.25 else 0,
    n_between_sets = if (side == "A") 1L else 0L)
  tab$order <- data.frame(view = "all", direction = "positive", order_type = "supercategory",
    category_id = sort(unique(assigned)), position = seq_along(unique(assigned)))
  tab
}

test_that("split source uses A above, B below, and does not impute missing cells", {
  a <- contact_contrast_fixture("A")
  b <- contact_contrast_fixture("B")
  summary <- lisaR:::lisa_contrast_contact_summary(a, b, c("C1", "C2", "C3"), top_genes = 6L)
  m <- summary$matrix
  expect_identical(m$side[m$row == "C1" & m$column == "C2"], "A")
  expect_equal(m$between_share[m$row == "C1" & m$column == "C2"], 0.25)
  expect_identical(m$side[m$row == "C2" & m$column == "C1"], "B")
  expect_equal(m$between_share[m$row == "C2" & m$column == "C1"], 0)
  expect_true(all(is.na(m$between_share[m$side == "diagonal"])))
  missing <- m$row == "C3" & m$column == "C1"
  expect_true(is.na(m$between_share[missing]))
  expect_identical(m$na_reason[missing], "category_pair_not_in_endpoint_matrix")
  expect_identical(unique(m$scale_max), 0.25)
  a$cells$status <- "not_evaluable"
  a$cells$between_share <- NA_real_
  a$cells$na_reason <- "a:no_sets;b:no_le"
  b$cells <- a$cells
  m <- lisaR:::lisa_contrast_contact_summary(a, b, c("C1", "C2"))$matrix
  expect_identical(m$na_reason[m$side == "B"], "b:no_sets;a:no_le")
})

test_that("recurrence counts distinct sets and gene classes reflect side-specific cores", {
  a <- contact_contrast_fixture("A")
  b <- contact_contrast_fixture("B")
  summary <- lisaR:::lisa_contrast_contact_summary(a, b, c("C1", "C2", "C3"))
  r <- summary$recurrence
  expect_identical(r$n_sets_with_gene[r$gene == "both" & r$category_id == "C1" & r$side == "A"], 1L)
  expect_identical(r$n_sets_with_gene[r$gene == "both" & r$category_id == "C2" & r$side == "A"], 0L)
  expect_identical(r$n_sets_with_gene[r$gene == "both" & r$category_id == "C3" & r$side == "B"], NA_integer_)
  expect_equal(summary$genes$class[match(c("both", "a", "b", "le"), summary$genes$gene)],
    c("core in both", "core in A only", "core in B only", "leading edge only"))
  expect_equal(summary$genes$n_sets_b[summary$genes$gene == "a"], 0L)
  expect_true(is.na(summary$genes$statistic_b[summary$genes$gene == "a"]))
})

test_that("empty saved endpoints have stable zero-row schemas", {
  e <- lisaR:::lisa_gene_contacts_tables()
  out <- lisaR:::lisa_contrast_contact_summary(e, e, character())
  expect_identical(unname(vapply(out, nrow, integer(1L))), c(0L, 0L, 0L))
  expect_true("between_share" %in% names(out$matrix))
})

test_that("a missing endpoint leaves the contrast evidence tree unchanged", {
  root <- withr::local_tempdir()
  output <- file.path(root, "report_pages", "contrast_evidence", "A_B", "C")
  dir.create(output, recursive = TRUE)
  index <- file.path(output, "index.html")
  writeLines("<!doctype html>", index)
  a <- file.path(root, lisaR:::lisa_gene_contacts_path("a", "C", "core"))
  dir.create(a, recursive = TRUE)
  meta <- list(analysis_a = "a", analysis_b = "b", collection = "C", tier = "core")
  expect_false(lisaR:::lisa_render_contrast_contacts(root, list(metadata = meta), output))
  expect_identical(list.files(output, recursive = TRUE), "index.html")
  expect_identical(readLines(index), "<!doctype html>")
})

joint_evidence_fixture <- function() {
  data <- data.frame(pathway = c("flip", "same", "A_only", "B_only", "no_LE", "bridge"),
    category_id = c("C1", "C1", "C1", "C1", "C1", "C2"),
    NES_a = c(2, 1, -2, 1, 1, 2), NES_b = c(-2, 2, 1, -2, 2, 1),
    significant_a = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
    significant_b = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
    leading_edge_state_a = c(rep("recorded", 4), "not_recorded", "recorded"),
    leading_edge_state_b = c(rep("recorded", 4), "not_recorded", "recorded"))
  le <- list(flip = list(a = c("x", "y"), b = c("x", "z")),
    same = list(a = "x", b = c("x", "y")), A_only = list(a = "z", b = "bad"),
    B_only = list(a = "bad", b = "other"), bridge = list(a = c("x", "y"), b = "bad"))
  edges <- do.call(rbind, lapply(names(le), function(id)
    do.call(rbind, lapply(names(le[[id]]), function(side)
      data.frame(pathway = id, side = side, symbol = le[[id]][[side]])))))
  list(metadata = list(collection = "C"), sets = data, leading_edges = edges)
}

test_that("offline joint assets survive the Explore export copy", {
  root <- withr::local_tempdir()
  output <- file.path(root, "report_pages", "contrast_evidence", "A_B", "C")
  dir.create(output, recursive = TRUE)
  index <- file.path(output, "index.html")
  writeLines(c('<html><head></head><body>',
    '<script src="assets/contrast-evidence.js"></script></body></html>'), index)
  dir.create(file.path(output, "assets"))
  file.create(file.path(output, "assets", "contrast-evidence.js"))
  for (side in c("a", "b")) {
    unit <- file.path(root, lisaR:::lisa_gene_contacts_path(side, "C", "core"))
    dir.create(unit, recursive = TRUE)
    dir.create(file.path(unit, "tables"))
    tables <- lisaR:::lisa_gene_contacts_tables()
    tables$meta <- data.frame(
      key = c("schema_version", "analysis_id", "collection", "tier", "min_similarity"),
      value = c("1", side, "C", "core", if (side == "a") "0.35" else "0.6"))
    for (name in setdiff(names(tables), c("pair_genes", "witness")))
      lisaR:::write_lisa_tsv(tables[[name]][setdiff(names(tables[[name]]),
        if (side == "a" && name %in% c("genes", "core")) c("log2FC", "padj") else character())],
        file.path(unit, "tables", paste0(name, ".tsv")))
  }
  evidence <- list(metadata = list(analysis_a = "a", analysis_b = "b",
    analysis_label_a = "A <baseline>", analysis_label_b = "B", collection = "C", tier = "core"),
    categories = data.frame(category_id = "C", category_display_name = "Category",
      macrogroup_id = "S", macrogroup_name = "Supercategory"),
    sets = joint_evidence_fixture()$sets[0, ], leading_edges = joint_evidence_fixture()$leading_edges[0, ])
  expect_true(lisaR:::lisa_render_contrast_contacts(root, evidence, output, "opposite"))
  html <- paste(readLines(index), collapse = "\n")
  expect_match(html, "data-help-only=\"true\"", fixed = TRUE)
  # Idempotence: a rebuild does not duplicate assets or markup.
  expect_true(lisaR:::lisa_render_contrast_contacts(root, evidence, output, "opposite"))
  expect_identical(paste(readLines(index), collapse = "\n"), html)
  expect_false(grepl("<baseline>", html, fixed = TRUE))
  pattern <- '(?<=id="contrast-contacts-data" type="application/json">)[^<]+'
  payload <- regmatches(html, regexpr(pattern, html, perl = TRUE))
  parsed <- jsonlite::fromJSON(payload)
  expect_identical(parsed$labels$A, "A <baseline>")
  expect_identical(parsed$expected_direction, "opposite")
  expect_match(parsed$network_note, "share at least 35% of their combined leading-edge genes", fixed = TRUE)
  local <- list.files(root, recursive = TRUE)
  expect_true(lisaR:::lisa_assert_report_paths(local))
  figure_dir <- file.path(output, "figures")
  figure_index <- lisaR:::read_lisa_tsv(file.path(figure_dir, "index.tsv"))
  expect_equal(nrow(figure_index), 24L)
  expect_true(all(file.exists(file.path(figure_dir, c(figure_index$figure, figure_index$source)))))
  source <- lisaR:::read_lisa_tsv(file.path(figure_dir, "joint_category_same_source.tsv"))
  expect_equal(nrow(source), 0L)
  expect_true(all(c("record", "significant_a", "fraction_b", "sign_class", "padj_a", "padj_b") %in% names(source)))
  destination <- withr::local_tempdir()
  copied <- lisaR:::lisa_explore_guarded_copy_tree(normalizePath(root), normalizePath(destination))
  expect_setequal(sub("^/", "", copied$path), local)
  relative <- file.path("report_pages", "contrast_evidence", "A_B", "C")
  exported <- file.path(destination, relative, "index.html")
  expect_identical(unname(tools::md5sum(exported)), unname(tools::md5sum(index)))
  sources <- regmatches(html, gregexpr('(?<=src=")[^"]+', html, perl = TRUE))[[1L]]
  expect_true(all(file.exists(file.path(dirname(exported), sources))))
  expect_true(all(file.exists(file.path(destination, relative,
    c("contacts.html", "contacts/matrix.tsv",
      "contacts/recurrence.tsv", "contacts/genes.tsv")))))
})

test_that("joint contrast views cluster independently and retain sign-flipping sets", {
  build <- lisaR:::lisa_contrast_joint_inputs
  scope <- lisaR:::lisa_contrast_joint_scope
  e <- joint_evidence_fixture()
  a <- b <- lisaR:::lisa_gene_contacts_tables()
  a$statistics <- data.frame(gene = c("x", "y", "z"),
    gene_stat = c(-9, 2, 7), log2FC = c(3, -2, 1), padj = c(.05, .01, NA))
  b$statistics <- data.frame(gene = c("x", "y", "other"),
    gene_stat = c(9, 2, 7), log2FC = c(2, 1, -1), padj = c(.01, .9, .8))
  a$assign <- data.frame(set_id = e$sets$pathway, category_id = e$sets$category_id,
    supercategory_id = "S")
  x <- build(e, a, b)
  expect_identical(x$union_le$flip, c("x", "y", "z"))
  expect_identical(x$union_le$A_only, "z")
  expect_identical(x$union_le$B_only, "other")
  expect_identical(x$nodes$colour_a[match(c("flip", "A_only", "B_only"), x$nodes$set_id)],
    c("#bb3434", "#2863a1", "#a2aab5"))
  expect_identical(x$nodes$colour_b[match(c("flip", "A_only", "B_only"), x$nodes$set_id)],
    c("#2863a1", "#a2aab5", "#2863a1"))
  params <- lisaR:::lisa_gene_contacts_params()
  run <- function(view, data = x, type = "category", id = "C1") {
    members <- if (type == "category") e$sets$pathway[e$sets$category_id == id] else e$sets$pathway
    scope(data, type, id, view, members, a$assign, params)
  }
  full <- run("all")
  same <- run("same")
  opp <- run("opposite")
  expect_equal(c(full$n_sets, same$n_sets, opp$n_sets), c(5L, 2L, 1L))
  expect_setequal(full$cards[[1L]]$nodes$set_id, c("flip", "same"))
  expect_identical(same$cards[[1L]]$nodes$set_id, "no_LE")
  expect_identical(same$cards[[2L]]$nodes$set_id, "same")
  expect_identical(opp$cards[[1L]]$nodes$set_id, "flip")
  expect_equal(opp$cards[[1L]]$nodes$draw_x, .5)
  expect_equal(nrow(opp$cards[[1L]]$edges), 0L)
  expect_equal(run("all", type = "supercategory", id = "S")$n_sets, 6L)
  core <- full$cards[[1L]]$genes
  expect_equal(core$padj_a[match(c("x", "y", "z"), core$gene)], c(.05, .01, NA))
  expect_equal(core$padj_b[match(c("x", "y", "z"), core$gene)], c(.01, .9, NA))
  expect_equal(core$fraction_a[match(c("x", "y", "z"), core$gene)], c(1, .5, 0))
  expect_equal(core$fraction_b[match(c("x", "y", "z"), core$gene)], c(1, .5, .5))
  expect_equal(core$sign_class[match(c("x", "y", "z"), core$gene)],
    c("same sign", "opposite sign", "A only"))
  expect_equal(x$values$sign_class[x$values$gene == "other"], "B only")
  extended <- lisaR:::lisa_joint_incidence(core, full$cards[[1L]]$nodes, x$leading)
  expect_identical(extended$leading_edge[extended$gene == "z" & extended$set_id == "flip"], "B")
  expect_identical(extended$leading_edge[extended$gene == "x" & extended$set_id == "flip"], "both")
  shuffled <- e
  shuffled$sets <- e$sets[rev(seq_len(nrow(e$sets))), ]
  shuffled$leading_edges <- e$leading_edges[rev(seq_len(nrow(e$leading_edges))), ]
  expect_identical(run("all", build(shuffled, a, b)), full)
})

test_that("expected direction is optional and rejects unrecognized views", {
  input <- data.frame(contrast_id = c("c1", "c2"), analysis_a = "a", analysis_b = "b")
  expect_identical(lisaR:::validate_lisa_contrast_index(input), input)
  expect_identical(lisaR:::lisa_contrast_expected_direction(), "all")
  expect_identical(lisaR:::lisa_contrast_expected_direction("same"), "same")
  expect_error(lisaR:::lisa_contrast_expected_direction("", missing_ok = FALSE), "expected_direction")
  input$expected_direction <- c(NA_character_, "opposite")
  expect_identical(lisaR:::validate_lisa_contrast_index(input), input)
  input$expected_direction[[2L]] <- "positive"
  expect_error(lisaR:::validate_lisa_contrast_index(input), "expected_direction")
})

test_that("gene summary keeps one row per gene sorted by sign class and DE values", {
  a <- contact_contrast_fixture("A")
  b <- contact_contrast_fixture("B")
  a$statistics <- data.frame(gene = c("both", "le", "a"), gene_stat = c(-2, 4, 7),
    log2FC = c(-4, 2, 8), padj = c(.01, .02, NA))
  b$statistics <- data.frame(gene = c("both", "le", "b"), gene_stat = c(3, 4, 7),
    log2FC = c(-5, -1, 8), padj = c(.03, NA, .04))
  extra <- a$genes[1, ]
  extra$direction <- "negative"
  a$genes <- rbind(a$genes, extra)
  summary <- lisaR:::lisa_contrast_contact_summary(a, b, c("C1", "C2", "C3"))$genes
  rows <- summary[match(c("both", "le", "a", "b"), summary$gene), ]
  expect_identical(rows$gene, head(summary$gene, 4))
  expect_identical(rows$sign_class, c("same sign", "opposite sign", "A only", "B only"))
  expect_equal(summary$n_sets_a[summary$gene == "both"], 2)
  expect_equal(rows$padj_a, c(.01, .02, NA, NA))
  expect_equal(rows$padj_b, c(.03, NA, NA, .04))
  expect_false(anyDuplicated(summary$gene) > 0)
})

test_that("contrast genes use sign class, the smaller padj and the larger absolute fold change", {
  genes <- data.frame(gene = c("D", "B", "A", "C", "E"),
    sign_class = c("opposite sign", "same sign", "same sign", "same sign", "same sign"),
    statistic_a = c(20, -4, NA, NA, 1), statistic_b = c(NA, 3, 4, NA, 0),
    log2FC_a = c(2, 2, -2, 99, 80), log2FC_b = c(-2, 1, 1, 2, 1),
    padj_a = c(.001, .1, NA, NA, .1), padj_b = c(.1, .2, .1, NA, .2))
  order <- lisaR:::lisa_contrast_contact_gene_order(genes)
  expect_identical(genes$gene[order], c("E", "A", "B", "C", "D"))
})
