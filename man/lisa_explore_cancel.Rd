% Maintained from the corresponding R source documentation.
\name{lisa_explore_cancel}
\alias{lisa_explore_cancel}
\title{Request cancellation of an exploration job}
\usage{
lisa_explore_cancel(ws, job_id)
}
\arguments{
\item{ws}{A workspace from \code{\link{lisa_explore_open}()}.}
\item{job_id}{The job identifier to cancel.}
}
\value{A list describing the cancellation outcome.}
\description{A queued job is cancelled at once. A running job is asked to stop and honours
the request at its next safe point; no process is ever forcibly terminated.}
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
lisa_explore_cancel(ws, job$job_id)
}
}
