# Settings for the figures and numerical results in the paper.
# Run scripts/03_results.R from the repository root.

packages <- c("ggplot2", "dplyr", "tidyr", "patchwork", "scales", "posterior")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install these R packages first: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

#here I'm matching the plotting inputs to the three completed publication chains.
run <- published_run()
inputs_file <- run$inputs_file
chain_files <- run$chain_files
inputs <- readRDS(inputs_file)
if (!identical(inputs$metadata$input_format, "count_spain_density_uniform_v2")) {
  stop("Expected the count-only model inputs with Spain and the uniform abundance prior.")
}
output_dir <- file.path("outputs", "results")
fig_dir <- file.path(output_dir, "Figures")
tab_dir <- file.path(output_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Read scaling from the fitted preparation instead of choosing new reference values.
reference <- inputs$metadata$reference_scaling
temperature <- inputs$metadata$visual_temperature_scaling
if (!is.list(reference) || !all(c("method", "area_to_m2", "ref_pond", "ref_trap") %in% names(reference)) ||
    !is.list(temperature) || !all(c("reference_c", "scale_c") %in% names(temperature))) {
  stop("The fitted reference-area, trap-count or temperature scaling metadata are missing.")
}
scaling <- c(reference$area_to_m2, reference$ref_pond, reference$ref_trap,
             temperature$reference_c, temperature$scale_c)
if (length(scaling) != 5L || any(!is.finite(scaling)) ||
    any(scaling[c(1, 2, 3, 5)] <= 0)) stop("Invalid fitted scaling metadata.")

# The fitted model stores pond area in units of 1,000 m² and reference temperatures in °C.
settings <- list(
  n_plot_draws = 2000L,
  n_sim_draws = 1000L,
  n_ppc_draws = 1000L,
  seed = 20261102,
  discard_saved = 0L,
  area_to_m2 = reference$area_to_m2,
  n_traps_std = 10,
  n_days_std = 60,
  max_days = 120,
  max_traps = 120,
  surface_step = 4,
  N0 = 100L,
  season_days = 60L,
  n_seasons = 5L,
  gap = 20L,
  sim_traps = c(10, 20),
  growth_column = "pooled_multiyear",
  include_future_releases = TRUE,
  scenario_density_capacity = inputs$metadata$population_prior$density_capacity,
  temp_ref_C = temperature$reference_c,
  temp_scale_C = temperature$scale_c,
  figure_dpi = 600,
  font_size = 15,

  # This is the analysis status saved in the original numerical tables.
  exploratory = TRUE
)

# The manuscript panels have no status caption. The tables keep the recorded status.
export <- function(x, name) {
  write.csv(x, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
}

save_fig <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height,
         dpi = settings$figure_dpi, bg = "white", limitsize = FALSE)
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height,
         device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE)
}

base_theme <- theme_bw(base_size = settings$font_size) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        plot.tag = element_text(face = "bold"), plot.caption = element_text(size = 9),
        strip.background = element_rect(fill = "grey95", colour = "grey70"))

letter <- function(p, tag) p + labs(title = NULL, subtitle = NULL, tag = tag)
gears <- c("Fyke", "Minnow", "Basking")
gear_cols <- c(Fyke = "#F8766D", Minnow = "#00BA38", Basking = "#619CFF")
