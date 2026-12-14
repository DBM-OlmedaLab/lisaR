\name{run_lisa_contrast}
\alias{run_lisa_contrast}
\title{Compare two completed LISA analyses}
\usage{
run_lisa_contrast(contrast_a, contrast_b, output_dir,
  comparison_name = NULL, contrast_a_label = "Contrast A",
  contrast_b_label = "Contrast B",
  universes = lisa_default_collections(), ...)
}
\arguments{
\item{contrast_a, contrast_b}{Compatible completed single-analysis result directories.}
\item{output_dir}{Directory in which to write the contrast.}
\item{comparison_name}{Contrast identifier.}
\item{contrast_a_label, contrast_b_label}{Labels shown in tables and plots.}
\item{universes}{Gene-set collections to compare. The five options are
\code{"GOBP-C2"}, \code{"GOMF"}, \code{"GOCC"}, \code{"PATHWAYS"} and
\code{"HALLMARKS"}.}
\item{...}{Additional presentation and export arguments passed to the contrast engine.
\code{category_nes_variants} selects a nonempty unique subset of
\code{c("clean", "percentages", "direction", "dispersion")}, defaulting to all four.
Medians, directional percentages and P25--P75 are calculated separately from
the significant gene sets on each side. The existing A-minus-B delta is not
recalculated; no confidence interval or delta percentile is inferred.
Exact annotated GSEA member tables are required for distribution variants.
Legacy summary-only inputs retain their existing plots and record unavailable
variants explicitly in the supplementary NES-variant manifest.}
}
\value{With one collection in \code{universes}, a list containing
\code{comparison_name}, \code{output_dir}, \code{universe}, the contrast
\code{summary}, and plot/input manifests. With several collections, as by
default, a named list with one such list per collection.}
\description{Compares semantic category summaries from two compatible LISA analyses.}
\examples{
\donttest{
project <- lisa_init_project(tempfile("lisa-example-"))
config <- file.path(project, "study.yml")
cfg <- yaml::read_yaml(config)
cfg$collections <- "GOBP-C2"
cfg$pipeline$workers <- 1L
cfg$report$category_nes_variants <- "clean"
cfg$report$formats <- list(png = FALSE, svg = FALSE, pdf = FALSE)
yaml::write_yaml(cfg, config)
result <- run_lisa(config)
analyses <- utils::read.delim(file.path(result$output_dir, "run", "single_de_status.tsv"))
contrast <- run_lisa_contrast(
  contrast_a = analyses$output_dir[analyses$analysis_id == "response_a" &
                                    analyses$collection == "GOBP-C2"],
  contrast_b = analyses$output_dir[analyses$analysis_id == "response_b" &
                                    analyses$collection == "GOBP-C2"],
  output_dir = tempfile("lisa-contrast-"), comparison_name = "response_a_vs_b",
  contrast_a_label = "Response A", contrast_b_label = "Response B",
  universes = "GOBP-C2", export_formats = "tsv", verbose = FALSE
)
head(contrast$summary)
}
}
