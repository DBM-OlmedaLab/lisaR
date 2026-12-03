% Maintained from the corresponding R source documentation.
\name{lisa_explore_execute_job}
\alias{lisa_explore_execute_job}
\title{Execute one queued exploration job}
\usage{
lisa_explore_execute_job(root, job_id)
}
\arguments{
\item{root}{The exploration workspace root.}
\item{job_id}{The queued job identifier.}
}
\value{Invisibly, the final job record.}
\description{Renders exactly one figure, validates the produced files and promotes the
result. This is the worker entry point; it is called in a separate process by
\code{\link{lisa_explore_submit}()} and is not normally invoked directly.}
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
lisa_explore_execute_job(ws$root, job$job_id)
}
}
