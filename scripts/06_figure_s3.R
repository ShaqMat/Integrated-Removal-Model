#Figure S3 and Table S3. This reads the three CSVs produced by scripts/05_fit_checks.R.
source("diagnostics/supplement_s3.R")

output_dir <- file.path("outputs", "fit_checks")
inputs <- file.path(output_dir, c(
  "all_check_and_method_cells.csv",
  "all_season_total_catches.csv",
  "all_season_method_totals.csv"
))
if (!all(file.exists(inputs))) {
  stop("Run Rscript scripts/05_fit_checks.R first. Missing ",
       paste(basename(inputs[!file.exists(inputs)]), collapse = ", "), call. = FALSE)
}

#Here I'm holding the seasonal catch fixed for Figure S3 and letting it vary for Table S3.
figure <- s3_prepare_figure(inputs[1], inputs[2])
table <- s3_prepare_table(inputs[2], inputs[3])
s3_write_figure(figure, output_dir)
s3_write_table(table, output_dir)
message("Saved Figure_S3.jpg, Table_S3.csv and both selection CSVs under ", output_dir)
