# Reproduce Figures 1–4 and S2 and the numerical results cited in the paper.
# Run from the repository root with Rscript scripts/03_results.R.

source("R/published_run.R", encoding = "UTF-8")
source("analysis/settings.R", encoding = "UTF-8")
source("analysis/posterior.R", encoding = "UTF-8")
source("analysis/site_parameters.R", encoding = "UTF-8")
source("analysis/capture_predictions.R", encoding = "UTF-8")

#here I'm using the same posterior rows for capture, area and trap-number effects.
source("analysis/figures_1_2.R", encoding = "UTF-8")
source("analysis/figure_3.R", encoding = "UTF-8")
source("analysis/figure_4.R", encoding = "UTF-8")

# Figure S2 compares observed and replicated catches using the fitted daily effort.
source("analysis/posterior_predictive.R", encoding = "UTF-8")
source("analysis/figure_s2.R", encoding = "UTF-8")
source("analysis/text_tables.R", encoding = "UTF-8")

message("Wrote figures to ", fig_dir, " and numerical results to ", tab_dir)
