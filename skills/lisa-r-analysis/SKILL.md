---
name: lisa-r-analysis
description: Install lisaR 1.1.0 and run, verify and share a LISA analysis of differential-expression results from R or RStudio. Use when someone wants gene set enrichment (GSEA) of a DESeq2, edgeR or limma results table grouped into biological categories, gene contacts between categories, or a comparison of two analyses.
---

# Run a lisaR analysis

lisaR takes differential-expression (DE) results that are already computed,
runs GSEA and groups the gene sets into biological categories. It writes a
report that opens in a web browser. Everything runs on the user's computer:
lisaR does not send data anywhere.

Work only through the exported R functions. Do not call internal functions
with `lisaR:::`, do not edit files inside the installed package, and do not
change the scientific settings to make a run pass.

## 1. Install the pinned release

R 4.1 or later is needed. Install the exact release:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("fgsea", update = FALSE, ask = FALSE)
remotes::install_github("DBM-OlmedaLab/lisaR", ref = "v1.1.0",
                        upgrade = "never", build_vignettes = FALSE)
```

Check it:

```r
library(lisaR)
stopifnot(packageVersion("lisaR") == "1.1.0")
```

If an older lisaR is installed, ask before replacing it: the user may need it
to reproduce earlier reports.

## 2. Ask before computing

Confirm with the user:

- the DE table or tables, and the software that produced them (DESeq2, edgeR
  or limma);
- the species (lisaR 1.1.0 has prepared resources for *Homo sapiens* only);
- what a positive value means, in one sentence, for each analysis
  (for example "Higher in treated than in control"). Never guess it;
- for two analyses, which one is subtracted from which (`contrast`);
- a new output folder. lisaR refuses an existing folder and never
  overwrites one.

Prepare the human gene-set memberships once. This records that the user
accepts the resource terms, so ask first:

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
  `columns = list(symbol = ..., logfc = ..., rank = ..., padj = ...)`.
  `rank` must be a signed statistic such as DESeq2 `stat` or limma `t`; never
  rank by log2 fold change or by a P value. edgeR `F` and `LR` statistics
  have no sign and are refused.
- `gene_contacts = TRUE` adds modules of related gene sets in each category
  and a summary of the genes shared between categories. Leave it out for the
  standard report.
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
```

`contrast` sets the order of the difference (here ON minus PRE); it is never
taken from the order of `de`. `contrast_direction` (`"all"`, `"same"` or
`"opposite"`) only chooses which gene sets the joint modules show when the
report opens; it does not change the analysis.

## 5. Verify and open

```r
check <- verify_lisa_run(result$output_dir)
stopifnot(identical(check$gate, "PASS"))
browseURL(result$report_index)
```

A report that opens in the browser is not proof of a complete run: report
the result of `verify_lisa_run()`. If it fails, show its `findings`.

## 6. Share the report

Do not copy the run folder: some of its paths are too long for Windows. Make
a portable copy and send the ZIP:

```r
export_lisa_report(result$output_dir, file.path(root, "share"),
                   name = "My_LISA_report")
```

The recipient extracts the whole ZIP and opens `report_index.html`.

## Windows

- Use a short folder such as `C:/lisa`. lisaR checks before the analysis that
  no path in the report is longer than 200 characters.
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

- Category mean NES summarises the gene sets of a category; it is not a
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
