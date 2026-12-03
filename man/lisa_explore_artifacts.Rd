% Maintained from the corresponding R source documentation.
\name{lisa_explore_artifacts}
\alias{lisa_explore_artifacts}
\title{List validated exploration artifacts}
\usage{
lisa_explore_artifacts(ws, request = NULL)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
\item{request}{Optional \code{\link{lisa_figure_request}()} to report a single figure.}
}
\value{A data frame of validated artifacts.}
\description{Reads the index and reports only artifacts that still validate. Nothing is
rendered.}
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
lisa_explore_artifacts(ws)
}
}
