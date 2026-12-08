# Repository file guide

For running the analysis, start with the [README](../README.md). To trace an old filename, use [original-files.csv](original-files.csv). Each source file has one row, including the files excluded from Git. The output paths in that inventory are relative to the repository root.

## Entry points

| File | What it does |
| --- | --- |
| [scripts/01_prepare.R](../scripts/01_prepare.R) | Optional. Reads the five original field files, builds compact inputs, compares the reconstruction with the archived inputs and saves two preparation audits. |
| [scripts/02_fit.R](../scripts/02_fit.R) | Optional. Uses the archived or locally prepared inputs to compile the published model and run three new chains. Controls the number of workers and sampling settings. |
| [scripts/03_results.R](../scripts/03_results.R) | Starts from the archived posterior. Runs the analysis files in order and writes main figures, Figure S2 and the numerical tables. |
| [scripts/04_convergence.R](../scripts/04_convergence.R) | Computes between- and within-chain diagnostics and produces the three S1 panels plus additional trace and density plots. |
| [scripts/05_fit_checks.R](../scripts/05_fit_checks.R) | Selects 200 joint samples from each chain and produces the removal fit checks used for S3. |
| [scripts/06_figure_s3.R](../scripts/06_figure_s3.R) | Turns three CSVs from step 05 into the Figure S3 timing comparison and Table S3 predictions for all sampled seasons. |

## Reading the model

Read the [model graph](../R/model/model_graph.R) first to see which parameters, observations and functions are connected. In variable names, `rem` denotes the original removal sites, `sp` the Spanish sites, and `cjs` the Sintra CMR component.

| File | What it does |
| --- | --- |
| [R/model/model_graph.R](../R/model/model_graph.R) | Defines the fitted NIMBLE graph, including trap and area effects, priors, repeated trapping, visual surveys, and the two removal datasets. |
| [R/model/capture_likelihood.R](../R/model/capture_likelihood.R) | Converts daily capture hazards into check-by-method probabilities, accumulates unchecked days, and evaluates removal counts and Sintra capture histories. |
| [R/model/population_process.R](../R/model/population_process.R) | Defines the uniform initial count, site capacity, annual population transitions and bounded distributions for growth and entry. |
| [R/model/samplers.R](../R/model/samplers.R) | Defines custom MCMC updates for augmented CMR histories, visual counts, releases and annual abundance paths. |
| [R/model/field_records.R](../R/model/field_records.R) | Sets calendars, field names, trap codes and original record corrections. Reads Sintra histories and both removal datasets and constructs the original effort arrays. |
| [R/model/visual_surveys.R](../R/model/visual_surveys.R) | Joins the complete observer counts, times and temperatures to the Sintra survey dates. |
| [R/model/prepare_data.R](../R/model/prepare_data.R) | Joins the three field datasets, computes the shared reference trap count and waterbody area, and attaches the Sintra visual observations. |
| [R/model/count_inputs.R](../R/model/count_inputs.R) | Compacts the field arrays into the seasons, check intervals and method cells used by NIMBLE. Constructs capacities, CMR augmentation, maps and audits. |
| [R/model/build_fit.R](../R/model/build_fit.R) | Chooses initial values, sets the monitored variables, configures samplers and builds or compiles a fit. |
| [R/model/model_checks.R](../R/model/model_checks.R) | Contains the original small synthetic checks for the likelihood, preparation, samplers and compiled model. |
| [R/model/packages.R](../R/model/packages.R) | Checks and loads the six packages used by the model and field readers. |
| [R/model_sources.R](../R/model_sources.R) | Loads the model modules in dependency order. Also assembles a self-contained source file that can be hashed and passed to each sampling worker. |
| [R/sampling.R](../R/sampling.R) | Manages workers, seeds, burn-in, thinning, attempt directories, checkpoint parts and completed chains. |

## Working from the saved chains

The analysis modules share the objects created in step 03. To change a label, scenario or calculation, edit the relevant module and run step 03 from the root.

| File | What it does |
| --- | --- |
| [R/published_run.R](../R/published_run.R) | Finds the fitted input and the three ordered chain files by relative path. Verifies their checksums before returning them. |
| [analysis/settings.R](../analysis/settings.R) | Loads the fitted input and plotting packages, then sets draw budgets, seed, plotting style, file formats and output locations. |
| [analysis/posterior.R](../analysis/posterior.R) | Reads completed chains, checks identities, computes full-chain parameter summaries and keeps balanced joint rows for predictions. |
| [analysis/site_parameters.R](../analysis/site_parameters.R) | Links posterior columns to their site, season, annual transition or survey and prepares the labelled parameter tables. |
| [analysis/capture_predictions.R](../analysis/capture_predictions.R) | Evaluates capture hazard and cumulative probability for the chosen gear, trap count, duration and area. |
| [analysis/figures_1_2.R](../analysis/figures_1_2.R) | Creates Figures 1–2 and their underlying scenario tables, including the fyke-net prediction surface. |
| [analysis/figure_3.R](../analysis/figure_3.R) | Simulates five trapping seasons, pairing site growth with historical entries. Saves the with-entry manuscript panel and the numerical results for both entry scenarios. |
| [analysis/figure_4.R](../analysis/figure_4.R) | Plots seasonal capture probabilities at the effort observed for each removal site and year. |
| [analysis/posterior_predictive.R](../analysis/posterior_predictive.R) | Reconstructs the effort-dependent capture probabilities and simulates replicated removal and visual data for the Figure S2 discrepancies. |
| [analysis/figure_s2.R](../analysis/figure_s2.R) | Summarizes overall and site-specific predictive discrepancies, exports their probabilities and draws Figure S2. |
| [analysis/text_tables.R](../analysis/text_tables.R) | Writes the numbers used in the text, including capture thresholds, recapture effects, equal trap-day comparisons and pond effects, plus settings and provenance. |
| [diagnostics/predict_removals.R](../diagnostics/predict_removals.R) | Calculates expected removals, predictive intervals and residuals by check, method and season for the 600-draw supplementary analysis. |
| [diagnostics/plot_fit_checks.R](../diagnostics/plot_fit_checks.R) | Ranks sites by count, timing and method discrepancies and plots observed and expected counts and residuals. |
| [diagnostics/supplement_s3.R](../diagnostics/supplement_s3.R) | Selects a different site for each of the four timing panels and formats unconditional predictive medians and intervals for Table S3. |

## Inputs, documentation and Git settings

| File | What it contains |
| --- | --- |
| [data/published/count_inputs.rds](../data/published/count_inputs.rds) | The original fitted input. Its main components are `data`, `constants`, `maps`, `overview`, `metadata` and `initial_support`. It includes the observed captures and effort needed to fit or evaluate the model. |
| [data/published/manifest.csv](../data/published/manifest.csv) | Expected path, byte size, MD5 and SHA-256 for the input and all six files in the companion ZIP. |
| [README.md](../README.md) | Installation, commands, published sampling settings and verification. |
| [docs/files.md](files.md) | This guide to the repository, companion and local inputs. |
| [docs/manuscript-guide.md](manuscript-guide.md) | Matches manuscript figures, tables and reported quantities to files. Documents numerical differences found in the original materials. |
| [docs/original-files.csv](original-files.csv) | One row per original file, with its purpose and a decision to retain, distribute separately, regenerate or archive it. |
| [.gitignore](../.gitignore) | Keeps local field records, unpacked posterior assets, generated fits and outputs out of Git. |
| [.gitattributes](../.gitattributes) | Sets consistent line endings for source and documentation. RDS files are binary. |

## Contents of the posterior companion

The paths below are created by extracting the companion ZIP in the repository root. All six files are exact copies from the completed run. Run `source("R/published_run.R"); published_run(verify_provenance = TRUE)` from R to verify these copies and the fitted input.

| File, under `data/published/` | What it contains |
| --- | --- |
| `chains/count_chain_1.rds` | Chain 1, seed 20261104, including its 37,500 × 305 posterior matrix and run identity. |
| `chains/count_chain_2.rds` | Chain 2, seed 20261105, with the same parameters and sampling schedule. |
| `chains/count_chain_3.rds` | Chain 3, seed 20261106, with the same parameters and sampling schedule. |
| `provenance/model_snapshot.R` | Exact combined model source loaded by the workers during the published fit. |
| `provenance/runner_snapshot.R` | Exact worker, checkpoint and chain assembly code used in that fit. |
| `provenance/run_identity.rds` | Original model, runner and input hashes, software versions and sampling settings recorded by the fit. |

## Local inputs for field preparation

All five original files are needed for step 01. Use the filenames below, including the spelling of `infromation`. They can stay in the original `Data` directory if you pass its path to step 01.

| Filename | Used for |
| --- | --- |
| `CMR Invasive turtles Sintra Jul2025.xlsx` | July Sintra capture histories, deployment effort and visual surveys. |
| `CMR Invasive turtles Sintra sept2025.xlsx` | September histories, effort and visual surveys for the same population. |
| `Trapping Datasheet Trachemys.xlsx` | Original removal sites, areas, deployment effort and captures. |
| `Spanish capture data.csv` | Capture events, identifiers, methods and dates for the two Spanish sites. |
| `Spanish Trap infromation data.csv` | Spanish trap identifiers and deployment intervals used to reconstruct effort. |

## Generated files from a new fit

The files below are produced under `outputs/refit/<mode>/`, where `<mode>` is `published` or `prepared`. For analysis figure and table outputs, use the manuscript guide and original filename inventory.

| File or pattern | Purpose |
| --- | --- |
| `count_inputs.rds`, `abundance_capacity_audit.csv`, `omitted_zero_information_checks.csv`, `preparation_sessionInfo.txt` | Under `prepared/`, the rebuilt inputs, site-capacity audit, checks omitted during compaction, and local preparation session. |
| `count_model.R` | The component model files assembled into one script for the workers. |
| `full_files.rds`, `sampling/full_files.rds` | Paths to the new finished chains, relative to the directory containing each list. |
| `sampling/{count_inputs.rds,model_snapshot.R,runner_snapshot.R,run_identity.rds}` | Local copies of the input and worker code and their run settings for this new fit. |
| `sampling/chain_manifest.csv`, `sampling/workers.log`, `sampling/workers_*/worker_build_status.rds` | Completion status, progress and worker build information. |
| `sampling/chain_NN/completed.rds` | Identity and checksum used to recognize a completed chain when restarting the workflow. |
| `sampling/chain_NN/attempt_NNN/count_chain_N.rds` | Complete post-burn-in samples for one uninterrupted chain attempt. |
| `sampling/chain_NN/attempt_NNN/parts/part_NNNNN.rds` | Intermediate sampling blocks. A block's retained rows belong to the chain and attempt that produced it. |
