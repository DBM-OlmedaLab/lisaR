% Maintained from the corresponding R source documentation.
\name{lisa_explore_status}
\alias{lisa_explore_status}
\title{Report the state of every requestable figure}
\usage{
lisa_explore_status(ws)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
}
\value{The catalog with a \code{state} column added.}
\description{Joins the read-only catalog with the index so an interface can render the six
product states without scheduling anything.}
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
table(lisa_explore_status(ws)$state)
}
}
