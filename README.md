# Turtle capture and removal model

Code for *Effort allocation and water-body size shape capture probability in invasive freshwater turtle management*. The manuscript uses the run saved as `Count_density_uniform_all_sites_mean_01`. It combines removal counts from 22 sites with capture–mark–recapture (CMR) and visual surveys at Sintra. To reproduce the published figures, **start with the three saved chains at step 03**. Steps 01 and 02 are for rebuilding the inputs or fitting the model again.

| I want to… | Start here |
| --- | --- |
| Recreate the published figures and numerical results | Follow the four commands below. |
| Find the exact plot or CSV behind a manuscript figure, table or reported value | [Manuscript guide](docs/manuscript-guide.md) |
| Understand or edit a particular part of the analysis | [Repository file guide](docs/files.md) |
| Decide what to keep from the original working folder | [Original file inventory](docs/original-files.csv). It gives a purpose, disposition and replacement path for each of the 171 files in the two source archives. |
| Read the statistical model or the likelihood for an unchecked trap day | [NIMBLE graph](R/model/model_graph.R) and [capture likelihoods](R/model/capture_likelihood.R) |

## Recreate the published results

1. Extract the repository ZIP, or clone the repository. Start in the `turtle-removal` directory containing this README.
2. Extract the contents of the companion file `turtle-removal-posterior.zip` **into this directory**. The three posterior files should now be at `data/published/chains/count_chain_1.rds` through `count_chain_3.rds`. The matching `data/published/count_inputs.rds` is already in the repository.
3. In R, install the packages for the results and Figure S1. The S3 scripts use base R.

   ```r
   install.packages(c("ggplot2", "dplyr", "tidyr", "patchwork", "scales",
                      "posterior", "coda", "MCMCvis"))
   ```

4. From a shell at the repository root, run the commands for the outputs you need. In RStudio, opening the repository as your working directory and running `source("scripts/03_results.R", encoding = "UTF-8")` is equivalent for the first command.

   ```sh
   Rscript scripts/03_results.R
   Rscript scripts/04_convergence.R
   Rscript scripts/05_fit_checks.R
   Rscript scripts/06_figure_s3.R
   ```

| Command | Output |
| --- | --- |
| `03_results.R` | Figures 1–4 and S2 as PNG and PDF in `outputs/results/Figures/`. The CSVs behind the figures, the manuscript text and the posterior predictive checks go in `outputs/results/Tables/`. |
| `04_convergence.R` | The three Figure S1 panels in `outputs/convergence/PNG/`, with a diagnostic table, plus a multipage trace and density PDF in `outputs/convergence/`. |
| `05_fit_checks.R` | Predicted and observed captures by check, method and season, the 600 selected draw IDs, site rankings and diagnostic plots in `outputs/fit_checks/`. |
| `06_figure_s3.R` | Reads the CSVs from step 05 and writes `Figure_S3.jpg`, `Table_S3.csv` and their panel and row selection records in the same directory. |

The results and convergence scripts can run independently. Step 06 depends on step 05. Each chain reader checks the files against the [published manifest](data/published/manifest.csv). Table S1 was assembled from site descriptions and observed field data. Table S2 describes the model priors. The manuscript guide identifies their sources and the results that warrant an author check.

## Which files belong in Git?

| Keep in Git | Distribute alongside a release | Keep with the original working records |
| --- | --- | --- |
| The contents of this repository ZIP, including the compact fitted input and checksum manifest. | `turtle-removal-posterior.zip`. It contains the three finished chains and the exact model, runner and run identity saved by the workers. | The five field files, original manuscript, notebook and historical exports. The field files include precise coordinates, observer information and free-text notes. They are only needed to rebuild inputs from field records. |

The 30 checkpoint parts were checked against their completed chains. All retained values are present in the three finished files. The old `full_files.rds` files pointed to the original computer. The new reader finds the chains by repository-relative paths. **The byte-identical chain files still contain the original computer's checkpoint paths as historical metadata**, including the local account directory. No results script follows those pointers. The source repository also retains the field readers' original observer labels and record corrections so that preparation can match the workbooks.

## Refit the model (optional)

For the fit or field-data preparation, install NIMBLE and the data-reading packages. Fitting needs a working C++ toolchain for NIMBLE compilation. The recorded fit used **R 4.4.2 and NIMBLE 1.1.0**. The original analysis session also recorded dplyr 1.1.4, tidyr 1.3.1, readxl 1.4.3, stringr 1.5.1, lubridate 1.9.3, ggplot2 4.0.3, patchwork 1.3.2, posterior 1.6.1 and coda 0.19-4.1.

```r
install.packages(c("nimble", "readxl", "dplyr", "tidyr", "stringr", "lubridate"))
```

To fit the published model directly to the archived observations, run the following from the repository root. One worker runs the three chains sequentially. The default of three workers runs them in parallel.

```sh
Rscript scripts/02_fit.R published 3
```

To rebuild the inputs from the field records, put the five original data files listed in the [file guide](docs/files.md) under `data/raw/`, or pass their directory as the argument to step 01. Then run the prepared-input fit.

```sh
Rscript scripts/01_prepare.R
Rscript scripts/02_fit.R prepared 3
```

Step 01 compares observations, model constants, index maps, initial support and summary counts with the archived input before saving. In newly prepared inputs the descriptive capture-prior label agrees with the graph. The historical input retains its original bytes. The fitted graph gives the five capture intercepts a Normal prior with mean −5 and SD 2. Their starting value is −10. The old README and the archived input label mistakenly described the prior as mean −10 and SD 1.

Each fit writes under `outputs/refit/published/` or `outputs/refit/prepared/`. Here “published” names the **input** to a new fit. The release posterior remains under `data/published/`. Use one fitting session for each output directory. That session can launch all three workers. The runner verifies the target identity before reusing a completed chain. An interrupted chain starts a fresh attempt because its full adaptation state was not saved.

## Recorded settings and checks

| Setting | Value used in the published fit |
| --- | --- |
| Target | `count_spain_density_uniform_v2`, with Spanish sites included and arithmetic reference area and trap count |
| Initial abundance | Uniform on the integers from 0 to the site capacity. Capacity is the floor of area in m² at 1 turtle/m². The CMR representation uses the corresponding inclusion model. |
| Sampling | 3 chains, each with 250,000 iterations, 100,000 burn-in, thinning by 4, and 37,500 retained draws for 305 monitored variables |
| Chain seeds | 20261104, 20261105, 20261106 |
| Checkpoint interval | 25,000 iterations |
| Derived results | All 112,500 draws for parameter summaries, 1,998 balanced joint rows for capture predictions, 1,000 simulations for Figure 3, 999 replicates for the Figure S2 checks and 600 joint draws for Figure S3 and Table S3 |

The archived chains were decoded independently during reorganization. For all 305 variables, the means, sample standard deviations, medians and central 95% limits agree with the archived summary CSV to rounding. The 4,873 capture scenarios behind Figures 1–2 also agree with the archived tables. The expected captures for all 66 seasons and the timing means and predictive standard deviations for 6,994 checks agree with the saved supplementary checks. Every cell of the archived Table S3 agrees with the manuscript.

These checks use the actual saved posterior. The reorganized R scripts also received structural and source-equivalence checks. End-to-end execution, refitting and fresh figure rendering still need an R environment. To run the original small-model checks with a compiler available, run the following in a fresh R session at the repository root.

```r
source("R/model_sources.R")
load_count_model()
check_count_workflow(compile = TRUE)
```
