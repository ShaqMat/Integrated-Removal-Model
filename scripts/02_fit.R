# Run from the repository root. With no arguments this fits the model to the
# input file used for the paper. Use "prepared" to fit the rebuilt field data.
args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript scripts/02_fit.R [published|prepared] [workers: 1, 2 or 3]"
input_set <- if (length(args)) args[[1L]] else "published"
if (length(args) > 2L || !input_set %in% c("published", "prepared")) stop(usage)
worker_arg <- if (length(args) == 2L) args[[2L]] else "3"
if (!worker_arg %in% c("1", "2", "3")) stop(usage)
workers <- as.integer(worker_arg)
run_dir <- file.path("outputs", "refit", input_set)
input_dir <- if (input_set == "published") file.path("data", "published") else run_dir
inputs_file <- file.path(input_dir, "count_inputs.rds")
if (!file.exists(inputs_file)) stop("Missing model input: ", inputs_file)
if (input_set == "published" &&
    unname(tools::md5sum(inputs_file)) != "6c0f39068a30cc7e834ada8756d6aa0b") {
  stop("The published input differs from the snapshot used for the three chains.")
}

source(file.path("R", "model_sources.R"))
runner_file <- file.path("R", "sampling.R")
source(runner_file)
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

#here I'm giving each worker the same model code and its own compilation folder.
# The runner keeps a copy of the model, inputs and settings beside the new chains.
model_file <- write_count_model(file.path(run_dir, "count_model.R"))
chain_files <- run_count_workflow(
  model_file = model_file,
  runner_file = runner_file,
  inputs_file = inputs_file,
  output_dir = file.path(run_dir, "sampling"),
  niter = 250000L,
  nburnin = 100000L,
  thin = 4L,
  nchains = 3L,
  workers = workers,
  seed = 20261103L,
  chunk_size = 25000L,
  benchmark_iterations = 20L,
  build_args = list(
    block_capture = TRUE,
    block_population = TRUE,
    path_scale = 50,
    path_adapt_until = 10000L,
    growth_scale = .01
  ),
  skip_completed = TRUE
)

# Store paths from this run folder so the chain list travels with the fit.
sampling_files <- readRDS(file.path(run_dir, "sampling", "full_files.rds"))
saveRDS(setNames(file.path("sampling", sampling_files), names(sampling_files)),
        file.path(run_dir, "full_files.rds"))
print(chain_files)
