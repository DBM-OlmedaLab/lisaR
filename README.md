<p align="center">
  <a href="https://olmedalab.org/lisaR/en/">
    <img src="docs/assets/lisa-logo.svg" width="620" alt="LISA: LLM-Inferred Semantic Annotation">
  </a>
</p>

# lisaR

**Analysis and semantic annotation of gene set enrichment results**

lisaR takes previously computed differential expression results, runs gene set
enrichment analysis (GSEA) and groups the results into biological categories.
Its portable report lets you inspect the gene sets and genes behind each
category.

The LISA dictionaries were prepared with the help of large language models.
During your analysis, lisaR applies those fixed assignments locally; it does
not send your data to a cloud-hosted LLM.

## Latest release

[lisaR 1.1.0](https://github.com/DBM-OlmedaLab/lisaR/releases/tag/v1.1.0): gene contacts, which show
the genes that hold related gene sets together and connect categories, and
joint modules for contrasts. See [NEWS](NEWS.md).

## Install lisaR

You need **R 4.1 or later**. Run this in R or RStudio:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("fgsea", update = FALSE, ask = FALSE)
remotes::install_github("DBM-OlmedaLab/lisaR", ref = "v1.1.0", upgrade = "never",
                        build_vignettes = FALSE)
```

The LISA dictionaries and category hierarchy are included. The example below
prepares the external gene-set memberships and downloads its DE table.

## Run your first analysis: Riaz ON

This example compares CR/PR responders with patients with progressive disease
during nivolumab treatment in
[Riaz et al. (2017)](https://doi.org/10.1016/j.cell.2017.09.028).
It uses DE results prepared from that study; it does not fit DESeq2 again.

Use a short writable root and new `riaz-data` and `riaz-on` directories.
The resource preparation records acceptance of the
[resource terms](https://olmedalab.org/lisaR/reader/dictionaries.html?lang=en).
This is a real-data run: enrichment and figure generation can take time.

<!-- BEGIN RIAZ ON EXAMPLE -->
```r
library(lisaR)

# Use a short, writable path. Change C:/lisa if needed.
root <- if (.Platform$OS.type == "windows") "C:/lisa" else "~/lisa"
root <- path.expand(root)
dir.create(root, recursive = TRUE, showWarnings = FALSE)

# Prepare the human gene-set membership resource once.
prepare_lisa_msigdb_resource(accept_terms = TRUE)

# Download the prepared Riaz data to a new directory.
riaz <- install_lisa_example_bundle(
  "riaz-gse91061",
  destination = file.path(root, "riaz-data")
)

# Analyse ON only: CR/PR responders versus PD during treatment.
result <- run_lisa(
  de = list(responders_vs_pd_on = file.path(
    riaz$bundle, "outputs", "lisa_inputs", "responders_vs_pd_on.tsv"
  )),
  output_dir = file.path(root, "riaz-on"),
  species = "Homo sapiens",
  method = "DESeq2",
  positive_direction =
    "Higher in CR/PR responders than in PD during treatment",
  mode = "standard"
)

stopifnot(identical(result$gate, "PASS"))
browseURL(result$report_index)
```
<!-- END RIAZ ON EXAMPLE -->

## Explore the report

Select **responders_vs_pd_on**, open a LISA plot and click a category to inspect
its member gene sets. Positive NES values point towards responders.
In the example below, stars give the significance of each category (adjusted
category P, robust Hommel correction). Dots show the mean NES of the
individually significant gene sets in the category; their size shows how many
there are. Stars do not measure the size of the effect.

<a href="vignettes/figures/how-lisar-summarises-riaz-on.png">
  <img src="vignettes/figures/how-lisar-summarises-riaz-on.png" width="1200" alt="Riaz ON example: GOBP-C2 categories with category significance stars on the left and the mean NES of individually significant gene sets on the right.">
</a>

The report includes PNG and SVG figures, source tables and R recipes.

## Share the report

To open the report on another computer, create a portable copy:

```r
export_lisa_report(result$output_dir, file.path(root, "riaz-on-share"),
                   name = "Riaz_ON_LISA")
```

This writes `riaz-on-share/Riaz_ON_LISA.zip`. Extract the whole archive
(Windows: right-click, **Extract All**) and open `report_index.html`. The
export keeps every path short enough for Windows, rewrites the links to match
and checks them all; a page opened inside the ZIP without extracting shows a
red warning instead of broken links. Do not copy the raw run folder instead:
some of its file paths are too long for Windows.

## Continue with your own data

1. [Get started](https://olmedalab.org/lisaR/reader/get-started.html?lang=en)
2. [Riaz](https://olmedalab.org/lisaR/reader/riaz-example.html?lang=en)
3. [CPTAC](https://olmedalab.org/lisaR/reader/cptac-example.html?lang=en)
4. [Your own results](https://olmedalab.org/lisaR/reader/your-own-results.html?lang=en)
5. [Read, explore and share](https://olmedalab.org/lisaR/reader/read-explore-share.html?lang=en)
6. [How lisaR summarises categories](https://olmedalab.org/lisaR/reader/how-lisar-summarises.html?lang=en)
7. [Dictionaries](https://olmedalab.org/lisaR/reader/dictionaries.html?lang=en)
8. [Troubleshooting](https://olmedalab.org/lisaR/reader/troubleshooting.html?lang=en)
9. [Licence and citation](https://olmedalab.org/lisaR/reader/licence-citation.html?lang=en)

If you work with a coding assistant that reads `SKILL.md` files, the
[lisa-r-analysis skill](skills/lisa-r-analysis/SKILL.md) tells it how to
install this release, run an analysis and check the report.

## Licence and citation

lisaR is free software under **GPL-3.0-or-later**, authored by David Olmeda
Casadomé. Copyright: Agencia Estatal Consejo Superior de Investigaciones
Científicas (CSIC). External resources retain their own terms.

[Licence and citation](https://olmedalab.org/lisaR/reader/licence-citation.html?lang=en) ·
[Report an issue](https://github.com/DBM-OlmedaLab/lisaR/issues)
