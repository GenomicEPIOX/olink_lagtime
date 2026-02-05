# survival_analysis.R
library(tidyverse)
library(survival)
library(broom)
library(parallel)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript survival_analysis.R <input_file> <output_base> <covariates_comma_sep> [protein_list_file]")
}

input_file <- args[1]
output_base <- args[2]
covariates_str <- args[3]
covariates <- trimws(unlist(strsplit(covariates_str, ",")))
protein_list_file <- if (length(args) >= 4) args[4] else NULL

message("Loading data from ", input_file)
df <- read_csv(input_file, show_col_types = FALSE)

# Identify proteins
if (!is.null(protein_list_file)) {
  proteins <- readLines(protein_list_file)
} else {
  # Guess proteins: numeric columns not in covariates or standard endpoint cols
  known_cols <- c("eid", "time_cancer_years", "status_cancer", "time_death_cancer_years", "status_death_cancer", covariates)
  # Also exclude date columns
  date_cols <- names(df)[sapply(df, is.Date)]
  # Also exclude char columns
  char_cols <- names(df)[sapply(df, is.character)]

  exclude_cols <- unique(c(known_cols, date_cols, char_cols))
  proteins <- setdiff(names(df), exclude_cols)
}

message("Found ", length(proteins), " proteins to analyze.")

# Function to run cox model
run_cox <- function(protein, data, time_col, status_col, covs) {
  # Formula
  f <- as.formula(paste("Surv(", time_col, ", ", status_col, ") ~ ", paste(c(protein, covs), collapse = " + ")))

  tryCatch({
    fit <- coxph(f, data = data)
    res <- tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == protein) %>%
      select(estimate, std.error, p.value, conf.low, conf.high) %>%
      mutate(protein = protein, n = nobs(fit), n_events = sum(fit$y[,2]))

    return(res)
  }, error = function(e) {
    return(NULL)
  })
}

# 1. Incidence Analysis
message("Running Cox models for Cancer Incidence...")
# Using mclapply for parallel processing (Unix only, generally)
results_list <- mclapply(proteins, function(p) {
  run_cox(p, df, "time_cancer_years", "status_cancer", covariates)
}, mc.cores = parallel::detectCores() - 1)

results_df <- bind_rows(results_list)

if (nrow(results_df) > 0) {
  out_file <- paste0(output_base, "_incidence.csv")
  write_csv(results_df, out_file)
  message("Incidence results saved to ", out_file)
}

# 2. Death Analysis
if ("status_death_cancer" %in% names(df)) {
  message("Running Cox models for Cancer Death...")
  results_death_list <- mclapply(proteins, function(p) {
    run_cox(p, df, "time_death_cancer_years", "status_death_cancer", covariates)
  }, mc.cores = parallel::detectCores() - 1)

  results_death_df <- bind_rows(results_death_list)

  if (nrow(results_death_df) > 0) {
    out_file <- paste0(output_base, "_death.csv")
    write_csv(results_death_df, out_file)
    message("Death results saved to ", out_file)
  }
}
