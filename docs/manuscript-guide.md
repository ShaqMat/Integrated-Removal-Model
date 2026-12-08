# Finding the figures and tables in the manuscript

The supplied manuscript, *Effort allocation and water-body size shape capture probability in invasive freshwater turtle management*, contains four main figures, three supplementary figures and three supplementary tables. The fitted run is `Count_density_uniform_all_sites_mean_01`. Start with the [repository instructions](../README.md) to load its saved inputs and three completed chains.

## Main figures

Run [03_results.R](../scripts/03_results.R). The figures go to `outputs/results/Figures/` in PNG and PDF format. Their numerical values go to `outputs/results/Tables/`.

| Figure | Which output to open | What to read from it |
| --- | --- | --- |
| 1 | `Fig1_capture_and_effort_effects` | Initial daily capture probability for one passive trap at the mean area of the 23 study locations, followed by the area and trap-number effects. Panel A values are in `Fig1_daily_capture_by_trap.csv`. |
| 2 | `Fig2_capture_probability_dynamics` | Predictions across numbers of traps, days of trapping, and waterbody areas. The four data tables are `Fig2_trap_predictions.csv`, `Fig2_day_predictions.csv`, `Fig2_area_predictions.csv` and `Fig2_fyke_surface.csv`. |
| 3 | `Fig3_multiseason_depletion_with_releases` | Five 60-day trapping seasons starting with 100 turtles. The manuscript uses additional entries drawn from historical transitions. In `Fig3_depletion_and_probability_zero.csv` and `text_values_depletion_thresholds.csv`, select the rows labelled `New releases: historical posterior`. The same table also contains the no-release comparison. |
| 4 | `Fig4_site_season_probabilities` | Seasonal capture probabilities under the observed effort at 22 removal sites. Each of the 66 site-years has one row in `Fig4_site_season_probabilities.csv`. |

The model recorded 37,500 draws per chain after burn-in and thinning. Parameter summaries and Figure 4 use all 112,500 draws. The prediction plots use 1,998 complete posterior rows (666 per chain). Figure 3 samples 1,000 of these rows for the depletion simulations. These counts explain why a derived prediction can differ slightly from a calculation using every retained draw.

## Supplementary materials

| Item | Where it comes from | What it contains |
| --- | --- | --- |
| Figure S1 | [04_convergence.R](../scripts/04_convergence.R) → `outputs/convergence/PNG/Convergence_01_Capture_and_abundance.png`, `Convergence_02_Area_recapture_and_growth.png`, `Convergence_03_Visual_and_entry.png` | These three PNGs in the source archive match the three images embedded in the manuscript byte for byte. They show traces, densities, rank-normalized split R-hat and bulk effective sample sizes. |
| Figure S2 | [03_results.R](../scripts/03_results.R) → `outputs/results/Figures/FigS_PPC_sites` | Site-level Bayesian posterior predictive p-values. The overall removal and visual-count results quoted in the text are in `PPC_overall.csv`. Equal allocation across the three chains gives 999 predictive replicates. |
| Figure S3 | [05_fit_checks.R](../scripts/05_fit_checks.R), then [06_figure_s3.R](../scripts/06_figure_s3.R) → `outputs/fit_checks/Figure_S3.jpg` | Conditional timing checks use the observed seasonal total and 200 joint draws per chain. `Figure_S3_selection.csv` identifies the four displayed site-seasons and their timing discrepancy scores. |
| Table S1 | Study-site descriptions and observed field data. The original table layout is in the manuscript. | The 22 site areas, season counts, deployment days and total removals agree with the fitted season maps (`index_map_season.rem.csv` and `index_map_season.sp.csv`). The original code has no writer for the complete formatted table, including countries and gear-specific effort ranges. |
| Table S2 | Model graph, custom count distributions and fitted preparation settings. The original table layout is in the manuscript. | The capture-intercept prior in the fitted graph is Normal with mean −5 and SD 2. The original README and a descriptive field in the archived prepared inputs gave mean −10 and SD 1. The intercepts start at −10. Refit and interpretation should follow the fitted graph. |
| Table S3 | [05_fit_checks.R](../scripts/05_fit_checks.R), then [06_figure_s3.R](../scripts/06_figure_s3.R) → `outputs/fit_checks/Table_S3.csv` | Unconditional predicted total and method-specific captures for all 66 site-seasons, alongside observations. Every cell of the archived CSV matches the manuscript table. Thirteen seasonal totals fall outside their pointwise 95% intervals. |

## Numerical checks

- **Abstract.** In `text_values_standardized_predictions.csv`, 10 traps deployed for 60 days at the mean area give median capture probabilities of 0.424 for minnow traps, 0.260 for fyke nets and 0.173 for basking traps. Figure 4's 66 median probabilities run from 0.0035 to 0.896. The 200 trap-day comparison (5 minnow traps × 40 days versus 20 × 10) is in `equal_trap_day_predictions.csv`.
- **Capture, abundance and visual surveys.** Use `text_values_trap_parameters.csv` and `text_values_recapture_effects.csv` for capture and recapture, `text_values_abundance.csv` and `text_values_growth_parameters.csv` for the removal populations, and `text_values_visual_parameters.csv` for visual availability and observer detection. The CMR abundance estimate is recorded as `N.cjs` in the parameter summaries.
- **Fit.** The six overall removal checks have p-values of zero in the archived 999 replicates. The visual-count p-value is 0.010. The 600-draw checks behind Figure S3 and Table S3 measure a different quantity and use a separate draw selection.

Three numerical details in the manuscript prose warrant checking against the archived exports before submission.

| Manuscript quantity | Manuscript text | Value in the corresponding export |
| --- | --- | --- |
| Figure 1A, basking trap, one day | 0.0006 | 0.000547947 in `Fig1_daily_capture_by_trap.csv` |
| Baited-trap hazard multiplier when area doubles | 0.794 | 0.792659 in `text_values_effort_effects.csv` |
| Naplas-to, 2015, basking captures conditional on observed check totals | Mean 7.5, 95% predictive interval 3–14 | Mean 7.5155, interval 3–13, in the `conditional_method_total` row of `all_season_method_totals.csv` |
