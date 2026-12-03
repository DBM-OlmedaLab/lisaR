% Generated manually for the isolated H2 handoff.
\name{lisa_explore_configure_kegg}
\alias{lisa_explore_configure_kegg}
\alias{lisa_explore_prepare_kegg_index}
\title{Configure and prepare cached native KEGG pathway maps}
\usage{
lisa_explore_configure_kegg(
  ws,
  cache_root,
  snapshot_id,
  species,
  max_abs_log2fc = 0.5,
  color_power = 1
)

lisa_explore_prepare_kegg_index(ws, analyses = NULL, collections = NULL)
}
\arguments{
  \item{ws}{An exploration workspace returned by \code{lisa_explore_open()}.}
  \item{cache_root}{Root of an existing local KEGG snapshot cache.}
  \item{snapshot_id}{Identifier of the immutable snapshot in \code{cache_root}.}
  \item{species}{\code{"Homo sapiens"} or \code{"Mus musculus"}.}
  \item{max_abs_log2fc}{Positive finite node-fill cap passed to the native painter.}
  \item{color_power}{Positive finite colour power passed to the native painter.}
  \item{analyses}{Optional analysis identifiers to prepare.}
  \item{collections}{Optional collection identifiers to prepare.}
}
\value{
\code{lisa_explore_configure_kegg()} invisibly returns the validated recorded
declaration. \code{lisa_explore_prepare_kegg_index()} invisibly returns the
prepared pathway/category index.
}
\description{
Declares an already materialised, immutable KEGG snapshot and explicitly
prepares the pathway index used by the exploration catalogue. Both operations
are cache-only. They never download a resource, install a package, run DE, GSEA
or ORA, or paint a pathway map.
}
\details{
The prepared index is bound to the source-run manifest and the declared
snapshot. Paintable rows also record a digest of the validated pathway-list,
pathway-link, KGML and base-image bytes. If that context changes, the index is
treated as unavailable until it is prepared again.
}
\examples{
\donttest{
project <- lisa_init_project(tempfile("lisa-example-"))
config <- file.path(project, "study.yml")
cfg <- yaml::read_yaml(config)
cfg$collections <- "GOBP-C2"
cfg$pipeline$workers <- 1L
cfg$report$category_nes_variants <- "clean"
cfg$report$formats <- list(png = FALSE, svg = FALSE, pdf = FALSE)
cfg$single_de <- cfg$single_de[1]
cfg$contrasts <- NULL
yaml::write_yaml(cfg, config)
result <- run_lisa(config)
ws <- lisa_explore_open(result$output_dir, tempfile("lisa-workspace-"))
cache_root <- tempfile("lisa-kegg-cache-")
for (type in c("pathway_list", "pathway_links")) {
  source <- tempfile(fileext = ".rds")
  saveRDS(setNames(character(), character()), source)
  lisaR:::lisa_store_kegg_snapshot(
    source, cache_root, "synthetic", "hsa", type, "all"
  )
}
for (type in c("kgml", "image")) {
  dir.create(file.path(cache_root, "kegg", "synthetic", "hsa", type))
}
lisa_explore_configure_kegg(ws, cache_root, "synthetic", "Homo sapiens")
lisa_explore_prepare_kegg_index(ws)
}
}
