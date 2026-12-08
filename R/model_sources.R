# Read the model from its component files or save a single copy for the MCMC workers.
# Run these helpers from the repository root or pass its path as project_dir.

count_model_files <- function(project_dir = ".") {
  modules <- c(
    "packages.R",
    "capture_likelihood.R",
    "population_process.R",
    "samplers.R",
    "model_graph.R",
    "field_records.R",
    "visual_surveys.R",
    "prepare_data.R",
    "count_inputs.R",
    "build_fit.R",
    "model_checks.R"
  )
  normalizePath(file.path(project_dir, "R", "model", modules), winslash = "/", mustWork = TRUE)
}

load_count_model <- function(project_dir = ".", envir = .GlobalEnv) {
  #Here I load the NIMBLE distributions before the graph and its samplers are used.
  for (path in count_model_files(project_dir)) {
    source(path, local = envir, encoding = "UTF-8")
  }
  invisible(envir)
}

write_count_model <- function(path, project_dir = ".") {
  #Here I put the same files in one script so each worker gets the whole fitted model.
  files <- count_model_files(project_dir)
  lines <- unlist(lapply(files, function(file) {
    c(paste("# Source file", basename(file)), readLines(file, encoding = "UTF-8"), "")
  }), use.names = FALSE)
  raw_script <- charToRaw(enc2utf8(paste0(paste(lines, collapse = "\n"), "\n")))

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".count_model_", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  writeBin(raw_script, tmp)
  #A saved run keeps its own source. If anything changed, start a separate run.
  if (!file.exists(path)) {
    if (!file.rename(tmp, path)) stop("Could not create model script at ", path)
  } else if (unname(tools::md5sum(path)) != unname(tools::md5sum(tmp))) {
    stop("The model source has changed since this run was prepared. Use a new run directory.")
  }
  invisible(normalizePath(path, winslash = "/", mustWork = TRUE))
}
