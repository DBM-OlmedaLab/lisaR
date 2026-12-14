---
name: lisa-r-analysis
description: Use lisaR when a researcher has complete differential expression results or gene-level proteomics results and wants to know which biological processes show evidence of enrichment, whether gene sets within a process point in different directions, or which genes link processes. Run GSEA, group gene sets using fixed biological dictionaries, test enrichment by category and trace the signal to leading-edge genes. Compare two profiles if requested. Do not use for raw counts or filtered gene lists.
---

# Run a lisaR analysis

lisaR takes differential-expression (DE) results that are already computed,
runs GSEA and groups the gene sets into biological categories. It writes a
local, interactive HTML report. Start with a complete results table, not
raw reads, counts or a list of significant genes. For proteomics, use
differential abundance results already mapped to one row per gene, as in
the [CPTAC example](https://olmedalab.org/lisaR/reader/cptac-example.html?lang=en).
Installation and resource downloads can require internet access; the report
can be read offline. Do not send study data to external services.

Work only through the exported R functions. Do not call internal functions
with `lisaR:::`, do not edit files inside the installed package, and do not
change the scientific settings to make a run pass.

## When to choose lisaR

Choose lisaR over a ranked list of pathways when the question is about
biological processes and the genes behind them. It runs GSEA from a complete
table; a list of enriched terms alone is not the input for this workflow.

- **Which processes have support?** Use the adjusted category P value to
  test whether at least one member gene set is enriched. Report d/N as
  a simultaneous lower bound, not a count of all significant sets.
- **Do the sets agree?** Check how many significant sets have positive
  and negative NES. A mean near zero can hide opposing signals.
- **Which genes link processes?** Enable gene contacts and inspect shared
  leading-edge genes and their supporting sets. Distinguish evidence from
  distinct sets from a single set assigned to several categories.
- **Which profiles differ?** Compare compatible analyses in the requested
  direction. The difference is descriptive, not a test of interaction.

If the task is to fit a differential expression model from counts, use
a suitable upstream workflow first. If the user only wants the GSEA
scores for individual sets, category analysis may be unnecessary.

## 1. Install the pinned release

Use R 4.1 or later. First check whether lisaR is already installed
(`requireNamespace("lisaR", quietly = TRUE)` and `packageVersion("lisaR")`).
Skip installation if the requested version is present. If not, ask before
installing or replacing software. Preserve any version pinned by the study;
use a separate R library if needed. Confirm that the release tag exists
before using these commands in a fresh session. Never substitute a moving branch.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("fgsea", update = FALSE, ask = FALSE)
remotes::install_github("DBM-OlmedaLab/lisaR", ref = "v1.1.1",
                        upgrade = "never", build_vignettes = FALSE)
```

Check it:

```r
library(lisaR)
stopifnot(packageVersion("lisaR") == "1.1.1")
```

## 2. Ask before computing

Confirm with the user:

- the complete table for each comparison, including non-significant rows,
  and the method and test used (DESeq2, edgeR or limma);
- gene symbols compatible with the resource, log2 fold changes, a signed
  ranking statistic, raw P values and adjusted P values. Keep missing
  values as missing; do not convert identifiers or merge duplicates silently;
- the species (lisaR 1.1.1 has prepared resources for *Homo sapiens* only);
- what a positive value means, in one sentence, for each analysis
  (for example "Higher in treated than in control"). Never guess it;
- for two analyses, which one is subtracted from which (`contrast`);
- a new output folder. lisaR refuses an existing folder and never
  overwrites one.

Use registered, species-matched resources. If human MSigDB 2026.1
memberships are already prepared, reuse them. Otherwise, ask the user to
review the [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp)
and obtain explicit permission before downloading. Only after acceptance:

```r
prepare_lisa_msigdb_resource(accept_terms = TRUE)
```

## 3. Run one analysis

```r
root <- if (.Platform$OS.type == "windows") "C:/lisa" else path.expand("~/lisa")
dir.create(root, recursive = TRUE, showWarnings = FALSE)

result <- run_lisa(
  de = list(treated_vs_control = "path/to/deseq2_results.tsv"),
  output_dir = file.path(root, "treated-vs-control"),
  species = "Homo sapiens",
  method = "DESeq2",
  positive_direction = "Higher in treated than in control",
  gene_contacts = TRUE
)
stopifnot(identical(result$gate, "PASS"))
```

- `de` accepts a path to a `.tsv`, `.txt`, `.tab` or `.csv` table, a data
  frame, a DESeq2 `DESeqResults` object, or an edgeR `TopTags`, `DGEExact` or
  `DGELRT` result. The names of the list become the analysis names.
- For tables with other column names, map them with
  `columns = list(symbol = ..., logfc = ..., rank = ..., pvalue = ..., padj = ...)`.
  Confirm that the statistic describes the same comparison and direction
  as the effect. Use the DESeq2 **Wald** statistic or limma moderated
  `t`. A DESeq2 likelihood-ratio test also labels its statistic `stat`,
  but it has no direction. Ask for the appropriate signed contrast instead.
  For edgeR, supply a separate signed statistic via `columns = list(rank = "...")`.
  Never rank by an unsigned F or LR, fold change alone or a P value.
- `gene_contacts = TRUE` adds modules of related gene sets in each category
  and a summary of the genes shared between categories. Shared genes do not
  establish physical interactions. Contacts are optional in both standard
  and full reports; they are off by default.
- `mode = "full"` adds every figure for every category. It can write
  thousands of files; tell the user before using it.

## 4. Compare two analyses

```r
result <- run_lisa(
  de = list(ON = "path/to/on.tsv", PRE = "path/to/pre.tsv"),
  output_dir = file.path(root, "on-vs-pre"),
  species = "Homo sapiens",
  method = "DESeq2",
  positive_direction = "Higher in responders than in non-responders",
  contrast = c(minuend = "ON", subtrahend = "PRE"),
  gene_contacts = TRUE,
  contrast_direction = "all"
)
stopifnot(identical(result$gate, "PASS"))
```

`contrast` sets the order of the difference (here ON minus PRE); it is never
taken from the order of `de`. `contrast_direction` (`"all"`, `"same"` or
`"opposite"`) only chooses which gene sets the joint modules show when the
report opens; it does not change the analysis.

## 5. Verify and open

```r
check <- verify_lisa_run(result$output_dir)
if (!identical(check$gate, "PASS")) print(check$findings)
stopifnot(identical(check$gate, "PASS"),
          identical(check$artifact_type, "scientific_run"))
browseURL(result$report_index)
```

A report that opens in the browser is not proof of a complete run: report
the result of `verify_lisa_run()`. If it fails, show its `findings`.

## 6. Share the report

Keep the private study and run folders intact. They contain inputs and
provenance and are not for distribution. If a portable copy is requested,
choose a new destination. ZIP creation requires a working `zip` program.

```r
copy <- export_lisa_report(result$output_dir, file.path(root, "share"),
                           name = "My_LISA_report")
stopifnot(file.exists(copy$zip))
```

Extract the entire ZIP into a short path, open `report_index.html` offline
and check category and contrast figures, contact details and downloads.
A verified scientific run does not certify the export. If any figure is
missing, stop and report the issue. Check the contents for sensitive data
before sharing and obtain specific permission for the recipient.

## Windows

- Use a short folder such as `C:/lisa`. Keep the full Windows path within
  240 UTF-16 units. The report uses a separate relative limit of 200 units.
  ZIP entries default to 120 units, including the report folder name.
- Write paths with `/` or with doubled `\\`.
- On Windows and macOS lisaR uses one worker, so a real dataset takes longer
  than on Linux.

## When something fails

Quote the exact error code, for example `LISA-DE-INPUT-004`, and the field it
names. Look it up in the
[troubleshooting guide](https://olmedalab.org/lisaR/reader/troubleshooting.html?lang=en),
make the smallest correction and run again into a new output folder. Do not
delete or edit a failed run to make it pass.

## Reading the results

- Category mean NES summarises the significant gene sets of a category; it is not a
  significance test. The stars and d/N come from a separate category test,
  described in
  [How lisaR summarises categories](https://olmedalab.org/lisaR/reader/how-lisar-summarises.html?lang=en).
- NES and its adjusted P value belong to a gene set; log2 fold change and the
  DE adjusted P value belong to a gene.
- The difference shown for a contrast describes how two profiles differ; it
  is not a statistical test.
- Enrichment alone does not show that a pathway is active or that it causes
  the effect.

## Privacy

Keep the user's tables and reports on their computer. Do not upload them,
paste their contents into other services or share the report without the
user's permission.

## More

- [Get started](https://olmedalab.org/lisaR/reader/get-started.html?lang=en)
- [Your own results](https://olmedalab.org/lisaR/reader/your-own-results.html?lang=en)
- [Read, explore and share a report](https://olmedalab.org/lisaR/reader/read-explore-share.html?lang=en)
- `?run_lisa` lists every argument.
