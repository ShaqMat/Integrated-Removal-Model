#here I'm using the files from the three-chain run used in the manuscript.
# Run this from the repository root. The manifest records the original file bytes.
published_run <- function(verify_provenance = FALSE) {
  manifest_file <- file.path("data", "published", "manifest.csv")
  if (!file.exists(manifest_file)) {
    stop("Start R in the turtle-removal repository root.", call. = FALSE)
  }

  manifest <- read.csv(manifest_file, colClasses = "character")
  chain_roles <- paste0("chain_", 1:3)
  roles <- c("inputs", chain_roles)
  if (verify_provenance) {
    roles <- c(roles, "model_source", "runner_source", "run_identity")
  }
  if (anyDuplicated(manifest$role) || !all(roles %in% manifest$role)) {
    stop("The published file manifest is incomplete or has duplicate roles.", call. = FALSE)
  }
  files <- manifest[match(roles, manifest$role), ]

  #This checks the whole chain file before any draws are pooled.
  missing <- files$path[!file.exists(files$path)]
  if (length(missing)) {
    stop(
      "Missing published files:\n", paste(missing, collapse = "\n"),
      "\nKeep count_inputs.rds from the repository and extract ",
      "turtle-removal-posterior.zip in the repository root.",
      call. = FALSE
    )
  }
  actual_md5 <- unname(tools::md5sum(files$path))
  bad <- is.na(actual_md5) | actual_md5 != files$md5
  if (any(bad)) {
    stop("Published file checksum differs:\n", paste(files$path[bad], collapse = "\n"),
         call. = FALSE)
  }
  list(inputs_file = files$path[files$role == "inputs"],
       chain_files = files$path[match(chain_roles, files$role)])
}
