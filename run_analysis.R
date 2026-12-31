# CBC-derived inflammatory indices and mortality prediction
# Run from the repository root. BOOTSTRAP_ITERATIONS defaults to 500.

packages <- c("survival", "dplyr", "tidyr", "readr", "purrr", "tibble", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "))
}
library(survival)
library(splines)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(tibble)
library(ggplot2)

data_file <- Sys.getenv("CBC_DATA_FILE",
                        "data_raw/DryadDB_bmjopen_2023_071937_R1_csv.csv")
B <- as.integer(Sys.getenv("BOOTSTRAP_ITERATIONS", "500"))
stopifnot(file.exists(data_file), !is.na(B), B >= 2L, B <= 500L)
dir.create("results", showWarnings = FALSE)
dir.create("results/checkpoints", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "results/session_info.txt")

source("R/01_data_preparation.R")
source("R/02_association_analysis.R")
source("R/03_prediction_functions.R")
source("R/04_internal_validation.R")
source("R/05_calibration_and_stability.R")
