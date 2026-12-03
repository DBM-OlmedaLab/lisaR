\name{add_lisa_category_inference}
\alias{add_lisa_category_inference}
\title{Add category inference to a new copy of saved LISA results}
\usage{
add_lisa_category_inference(source_run, output_dir, term2gene = NULL,
  plot_formats = c("png", "svg"))
}
\arguments{
\item{source_run}{Existing complete LISA run directory.}
\item{output_dir}{New destination directory; never an existing run.}
\item{term2gene}{Exact TERM2GENE resource used by the source run. Its saved
checksum is verified. With NULL, use the saved pipeline metadata path.}
\item{plot_formats}{Formats to generate: png, svg, pdf.}
}
\value{Invisibly, the new run directory. Original fgsea provenance is preserved;
the new inference records its input hashes and method separately.}
\description{Reuse raw fgsea results without rerunning enrichment. The source
run is untouched and the destination must not exist. Rebuild the report in the
copy with the installed scripts/build_LISA_report.R. New run_lisa() runs include
this layer automatically. HALLMARKS and descriptive DE-vs-DE comparisons do not
receive category inference.}
\details{Robust closed testing uses hommel(simes=FALSE), one family per analysis
across applicable LISA category collections, and all eligible raw gene-set
P values including unclassified sets. Missing eligible P values become 1.
Identical hypotheses repeated across collections contribute their maximum
P value once. A category is significant at adjusted P <= 0.05, equivalent to
at least one member supported by the simultaneous 95 percent lower count.
The count is obtained by inversion of the same public closed partial-conjunction
tests to preserve this equivalence at machine-precision boundaries. NES
direction remains descriptive.}
\references{Goeman et al. (2019), Biometrika 106, 841--856.
\doi{10.1093/biomet/asz041}}
\examples{
root <- tempfile("lisa-saved-example-")
dir.create(root)
origin <- file.path(root, "source")
out <- file.path(root, "derived")
collection <- file.path(origin, "outputs", "single_de", "A", "collection_GOBP-C2")
for (d in c("qc", "inputs", "enrichment", "lisa_tables", "plots")) dir.create(file.path(collection, d), recursive = TRUE)
dir.create(file.path(origin, "config")); dir.create(file.path(origin, "audit"))
write <- lisaR:::write_lisa_tsv
t2g <- file.path(root, "term2gene.tsv")
write(data.frame(gs_name = rep("set1", 2), gene_symbol = c("G1", "G2")), t2g)
write(data.frame(analysis_id = "A", label = "Analysis A"), file.path(origin, "config", "de_index.tsv"))
write(data.frame(analysis_collection = "GOBP-C2"), file.path(origin, "lisa_collection_registry.tsv"))
write(data.frame(analysis_id = "A", collection = "GOBP-C2", status = "completed"), file.path(origin, "single_de_status.tsv"))
write(data.frame(key = "term2gene", value = t2g), file.path(origin, "lisa_pipeline_metadata.tsv"))
write(data.frame(role = "term2gene_resource", sha256 = lisaR:::lisa_sha256_file(t2g)), file.path(origin, "resource_inventory.tsv"))
write(data.frame(pathway = "set1", eligible_for_gsea = TRUE, ranked_gene_count = 2, pval = .001, NES = 2), file.path(collection, "qc", "A_GSEA_universe_ledger.tsv"))
write(data.frame(symbol = c("G1", "G2"), rank_value = c(2, -1)), file.path(collection, "inputs", "A_ranked_genes.tsv"))
write(data.frame(pathway = "set1", category_id = "category1"), file.path(collection, "enrichment", "A_GSEA_semantic_annotated.tsv"))
write(data.frame(lisa_dictionary_path = "not_used"), file.path(collection, "qc", "A_ranking_qc.tsv"))
write(data.frame(category_id = "category1", display_name = "Category one"), file.path(collection, "qc", "lisa_category_palette.tsv"))
write(data.frame(gene_set_id = "set1", category_id = "category1"), file.path(collection, "qc", "lisa_category_membership.tsv"))
manifest <- lisaR:::lisa_run_manifest(origin)
write(manifest, file.path(origin, "run_manifest.tsv"))
add_lisa_category_inference(origin, out, plot_formats = character())
}
