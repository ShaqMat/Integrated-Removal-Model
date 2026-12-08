# Run from the repository root. Pass the folder with the five original field files
# as the first argument if you keep them somewhere other than data/raw.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript scripts/01_prepare.R [raw-directory]")
raw_dir <- if (length(args)) args[[1L]] else file.path("data", "raw")
run_dir <- file.path("outputs", "refit", "prepared")

raw_files <- c(
  "CMR Invasive turtles Sintra Jul2025.xlsx",
  "CMR Invasive turtles Sintra sept2025.xlsx",
  "Trapping Datasheet Trachemys.xlsx",
  "Spanish Trap infromation data.csv",
  "Spanish capture data.csv"
)
absent <- raw_files[!file.exists(file.path(raw_dir, raw_files))]
if (length(absent)) {
  stop("Missing field files in ", raw_dir, ":\n", paste(absent, collapse = "\n"))
}

source(file.path("R", "model_sources.R"))
load_count_model()

#here I'm joining the two visits to Sintra and lining up the removals and
# trapping effort for each site. The Spanish files have their own trap codes.
cfg <- turtle_prep_settings()
cfg$reference_mean <- "arithmetic"
cfg$n_aug <- 2000L
prep <- prepare_turtle_data(raw_dir, cfg)
print(prep$audit_summary)

# Here each site's area sets its upper count at one turtle per square metre.
# prepare_count_inputs also adds unseen histories so Sintra can reach this limit.
inputs <- prepare_count_inputs(
  prep = prep,
  forecast = FALSE,
  density_capacity = 1,
  abundance_max = NULL,
  capacity_override = data.frame(dataset = character(), site = character(), capacity = integer()),
  release_mean = 4,
  release_max = 100L,
  growth_meanlog = 0,
  growth_sdlog = .10
)

# Check the reconstructed observations, priors, index order and starting limits
# against the file used by the three archived chains.
published_file <- file.path("data", "published", "count_inputs.rds")
published <- readRDS(published_file)
components <- c("data", "constants", "maps", "initial_support", "overview")
for (component in components) {
  difference <- all.equal(published[[component]], inputs[[component]], tolerance = 1e-10)
  if (!isTRUE(difference)) {
    stop("Rebuilt ", component, " differ from the published input:\n",
         paste(difference, collapse = "\n"))
  }
}

# Save the rebuilt inputs separately so we can still open the original fit.
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
input_file <- file.path(run_dir, "count_inputs.rds")
if (file.exists(input_file)) {
  if (!identical(readRDS(input_file), inputs)) {
    stop("A different preparation already exists in ", run_dir,
         ". Move the previous prepared run before saving a new one.")
  }
} else {
  temporary <- tempfile("count_inputs_", tmpdir = run_dir)
  saveRDS(inputs, temporary)
  if (!file.rename(temporary, input_file)) stop("Could not save ", input_file)
}
write.csv(inputs$metadata$population_prior$abundance_audit,
          file.path(run_dir, "abundance_capacity_audit.csv"), row.names = FALSE)
write.csv(inputs$metadata$omitted_zero_information_checks,
          file.path(run_dir, "omitted_zero_information_checks.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(run_dir, "preparation_sessionInfo.txt"))
print(inputs$overview)
message("Rebuilt model inputs agree with the published inputs. Saved to ", input_file)
