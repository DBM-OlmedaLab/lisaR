% Maintained from the corresponding R source documentation.
\name{lisa_explore_plan}
\alias{lisa_explore_plan}
\title{Plan one exact figure without rendering it}
\usage{
lisa_explore_plan(ws, request)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
\item{request}{A \code{\link{lisa_figure_request}()}.}
}
\value{A list describing the request, its state and its inputs.}
\description{Determines whether a figure is applicable, which saved inputs it needs and
what its current state is. Nothing is rendered and nothing is scheduled.}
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
request <- lisa_figure_request(
  unit_type = "single_de", analysis_id = "response_a",
  collection = "GOBP-C2", category_id = "SYN_SIGNAL", product = "volcano"
)
lisa_explore_plan(ws, request)
}
}
