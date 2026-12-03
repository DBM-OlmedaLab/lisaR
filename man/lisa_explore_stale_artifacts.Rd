% Maintained from the corresponding R source documentation.
\name{lisa_explore_stale_artifacts}
\alias{lisa_explore_stale_artifacts}
\title{Report index entries that are no longer current}
\usage{
lisa_explore_stale_artifacts(ws)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
}
\value{A data frame of stale entries with the reason each is stale.}
\description{Lists artifacts whose own files still validate but whose reuse key no longer
matches the key the same request would be minted with today, because the
source run, the presentation policy or the engine has changed. These entries
are deliberately hidden from \code{\link{lisa_explore_artifacts}()} and from every export;
this function exists so their exclusion is visible rather than silent.}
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
lisa_explore_stale_artifacts(ws)
}
}
