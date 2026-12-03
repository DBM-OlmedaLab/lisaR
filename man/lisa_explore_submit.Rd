% Maintained from the corresponding R source documentation.
\name{lisa_explore_submit}
\alias{lisa_explore_submit}
\title{Submit one exact figure for generation}
\usage{
lisa_explore_submit(ws, request, background = TRUE)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
\item{request}{A \code{\link{lisa_figure_request}()}.}
\item{background}{Run in a separate R process. Requires the optional \code{callr} package; set \code{FALSE} to run in the calling process.}
}
\value{A list with the job identifier, the reuse key and the resulting state.}
\description{Schedules exactly one figure. Repeating a submission that is already
validated, queued or running returns the existing result or job instead of
starting a second one.}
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
job <- lisa_explore_submit(ws, request, background = FALSE)
job$state
}
}
