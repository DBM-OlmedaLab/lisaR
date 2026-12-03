% Maintained from the corresponding R source documentation.
\name{lisa_explore_catalog}
\alias{lisa_explore_catalog}
\title{Enumerate every figure that can be requested}
\usage{
lisa_explore_catalog(ws, refresh = FALSE)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
\item{refresh}{Recompute the catalog instead of reusing the cached copy.}
}
\value{A data frame with one row per requestable figure.}
\description{Reads the saved evidence of the source run and returns one row per
requestable figure. No generator is invoked and nothing is written inside the
source run. A catalog cache may be written in the separate exploration workspace.}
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
head(lisa_explore_catalog(ws))
}
}
