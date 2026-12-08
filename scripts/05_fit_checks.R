#Supplementary removal checks. Run from the repository root after adding the published chains.
source("R/published_run.R")
source("diagnostics/predict_removals.R")
source("diagnostics/plot_fit_checks.R")

fit <- published_run()
inputs <- readRDS(fit$inputs_file)
output_dir <- file.path("outputs", "fit_checks")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

#Here I'm taking 200 complete rows per chain. Keeping the abundance and capture
#parameters from the same iteration preserves their posterior dependence.
draws_per_chain <- 200L
selection_seed <- 20261120L
input_hash <- unname(tools::md5sum(fit$inputs_file))
set.seed(selection_seed)
sample_rows <- vector("list", length(fit$chain_files))
selected <- audit <- chain_summary <- sample_rows
first_identity <- NULL

for (chain in seq_along(fit$chain_files)) {
  file <- fit$chain_files[chain]
  saved <- readRDS(file)
  if (is.null(first_identity)) first_identity <- saved$run_identity
  stopifnot(
    identical(saved$run_identity, first_identity),
    identical(as.character(saved$input_hash), input_hash),
    identical(saved$run_identity$model_version, inputs$metadata$input_format),
    saved$chain == chain, saved$seed == first_identity$seed + chain,
    saved$niter == 250000L, saved$nburnin == 100000L, saved$thin == 4L
  )

  samples <- as.matrix(saved$samples)
  iterations <- seq.int(saved$nburnin + saved$thin, saved$niter, by = saved$thin)
  stopifnot(nrow(samples) == length(iterations), is.numeric(samples), all(is.finite(samples)))
  colnames(samples) <- gsub("[[:space:]]", "", colnames(samples))
  stopifnot(!is.null(colnames(samples)), !anyDuplicated(colnames(samples)))
  if (chain > 1L) stopifnot(identical(colnames(samples), colnames(sample_rows[[1L]])))
  rows <- sort(sample.int(nrow(samples), draws_per_chain))
  sample_rows[[chain]] <- samples[rows, , drop = FALSE]

  selected[[chain]] <- data.frame(
    file = basename(file), chain = chain, seed = saved$seed,
    row_in_file = rows, iteration = iterations[rows]
  )
  audit[[chain]] <- data.frame(
    file = basename(file), chain = chain, seed = saved$seed, kind = "complete chain",
    start_iteration = 1L, end_iteration = saved$niter, retained_rows = nrow(samples),
    input_hash = input_hash, selected_rows = length(rows)
  )
  chain_summary[[chain]] <- data.frame(
    chain = chain, seed = saved$seed, source = "completed file", files = 1L,
    available_post_burnin_draws = nrow(samples), first_retained_iteration = min(iterations),
    last_retained_iteration = max(iterations), complete_post_burnin_coverage = TRUE,
    selected_joint_draws = length(rows)
  )
  rm(saved, samples)
}
draws <- do.call(rbind, sample_rows)
stopifnot(nrow(draws) == 600L)

#This shifts the seed by one, as in the published checks, before simulating captures.
predictions <- calculate_predictions(inputs, draws, seed = selection_seed + 1L)
ranking <- rank_sites(predictions$checks, top_sites = 4L, typical_sites = 2L)
tables <- list(
  file_and_chain_audit = do.call(rbind, audit),
  selected_joint_draws = do.call(rbind, selected),
  chain_summary = do.call(rbind, chain_summary),
  all_check_and_method_cells = predictions$checks,
  all_season_method_totals = predictions$methods,
  all_season_total_catches = predictions$seasons,
  site_discrepancy_ranking = ranking$overall,
  site_discrepancy_by_target = ranking$by_target
)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE, na = "NA")
}

#Here I'm plotting both the six comparison sites and the full set of removal sites.
plot_fit_checks(predictions, ranking, output_dir, partial = FALSE)
all_sites <- ranking
all_sites$overall$plot_selection <- "all-site diagnostic"
plot_fit_checks(predictions, all_sites, output_dir, partial = FALSE, file_prefix = "all_sites")
message("Saved the site and season checks under ", output_dir)
