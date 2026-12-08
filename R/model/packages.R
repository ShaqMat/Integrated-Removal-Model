# Packages for fitting the model and reading the field records

required <- c("nimble", "readxl", "dplyr", "tidyr", "stringr", "lubridate")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install these packages first: ", paste(missing, collapse = ", "))
library(nimble)
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
