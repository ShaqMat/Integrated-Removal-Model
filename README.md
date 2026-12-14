# Integrated removal model for invasive freshwater turtles

Code and prepared observations for *Effort allocation and water-body size shape capture probability in invasive freshwater turtle management*.

The model combines turtle removal counts from 22 sites with capture–mark–recapture and visual survey data from Sintra, Portugal. The analysis examines how trap type, trapping effort and water-body area affect capture probability.

**To reproduce the manuscript results, start at step 03.** The repository includes the prepared observations and the three original posterior chains. You can regenerate the figures and numerical results without fitting the model again.

[Manuscript guide](docs/manuscript-guide.md) · [Figures](outputs/results/Figures/) · [Numerical tables](outputs/results/Tables/) · [Convergence diagnostics](outputs/convergence/) · [Supplementary checks](outputs/fit_checks/)

## Reproduce the results

Download or clone the repository. In R or RStudio, set the working directory to the folder containing this README. Use a fresh copy if you want to keep the supplied outputs for comparison, as the scripts write to the same paths.

### 1. Verify the archived fit

Run these commands in R before installing any additional packages.

```r
source("R/published_run.R")
published_run(verify_provenance = TRUE)
```

The function checks the MD5 hashes of all seven files in the [manifest](data/published/manifest.csv). On success it prints the path to `count_inputs.rds` and the paths to three completed chains. The check also covers the original model source, sampling code and run identity in `data/published/provenance/`.

### 2. Install the analysis packages

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork", "scales",
                   "posterior", "coda", "MCMCvis"))
```

### 3. Regenerate the figures and tables

Run the following in R. Step 06 uses the CSV files written by step 05.

```r
source("scripts/03_results.R", encoding = "UTF-8")
source("scripts/04_convergence.R", encoding = "UTF-8")
source("scripts/05_fit_checks.R", encoding = "UTF-8")
source("scripts/06_figure_s3.R", encoding = "UTF-8")
```

| Step | Output | Location |
| --- | --- | --- |
| 03 | Figures 1–4 and S2, posterior summaries, predictive checks and values reported in the text | `outputs/results/` |
| 04 | Figure S1, convergence statistics, trace and density plots | `outputs/convergence/` |
| 05 | Observed and predicted captures by check, method and season | `outputs/fit_checks/` |
| 06 | Figure S3, Table S3 and their selection records | `outputs/fit_checks/` |

The [manuscript guide](docs/manuscript-guide.md) links reported quantities to individual files and explains the sources for Tables S1 and S2. Step 03 records the R and package versions in `outputs/results/sessionInfo.txt`.

## Reference results and diagnostics

The original run, `Count_density_uniform_all_sites_mean_01`, retained 37,500 draws per chain for 305 monitored quantities. Two useful checks are the median Sintra abundance (`N.cjs`) of 537 turtles, with a central 95% credible interval of 416–715, and the 22,144 removals across 66 site-seasons in the Figure 4 table.

The largest R-hat was 1.0059. Twenty-four visual survey quantities had bulk effective sample sizes below 400. Tail effective sample size was undefined for `releases.rem[1]`, which reached its upper limit of 100 in 10.6% of draws. The [full diagnostics table](outputs/results/Tables/diagnostics_sorted.csv) includes all monitored quantities.

The [overall predictive checks](outputs/results/Tables/PPC_overall.csv) gave probabilities of zero for all six removal discrepancies across 999 replicates and 0.010 for visual counts. In the separate [seasonal check](outputs/fit_checks/all_season_total_catches.csv), 13 of 66 observed totals fell outside their pointwise 95% predictive intervals. These discrepancies warrant caution when interpreting the predictions.

## Optional refit

The original fit used R 4.4.2 and NIMBLE 1.1.0. Refitting requires a working C++ compiler. Install the model dependencies in R.

```r
install.packages(c("nimble", "readxl", "dplyr", "tidyr", "stringr", "lubridate"))
```

To fit the model to the included observations, run this command in a terminal from the repository root.

```sh
Rscript scripts/02_fit.R published 3
```

The last argument sets the number of workers. Use `1` to run the three chains sequentially. Each chain runs for 250,000 iterations, discards 100,000 as burn-in and retains every fourth draw. The chain seeds are 20261104, 20261105 and 20261106.

New fits are saved under `outputs/refit/published/`. Steps 03–05 continue to read the original chains in `data/published/chains/` and step 06 uses the outputs of step 05.

## Field data and model specification

Step 01 rebuilds the prepared input from five original field files. These files contain precise locations, observer information and field notes and are excluded from the repository. The included [prepared input](data/published/count_inputs.rds) is sufficient for both the archived analysis and a new fit.

The [model graph](R/model/model_graph.R) specifies the priors and observation processes. The [capture likelihood](R/model/capture_likelihood.R) accounts for days between trap checks. The five capture intercepts have Normal priors with mean −5 and standard deviation 2. Their starting value is −10. A historical label in the archived input describes the prior incorrectly.

