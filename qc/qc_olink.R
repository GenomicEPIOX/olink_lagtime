# qc_olink.R
# Script to perform Quality Control on Olink protein data using R

library(tidyverse)
library(data.table)

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript qc_olink.R <input_file> <output_dir> [thresh_sample] [thresh_protein]")
}

input_file <- args[1]
output_dir <- args[2]
thresh_sample <- if (length(args) >= 3) as.numeric(args[3]) else 0.5
thresh_protein <- if (length(args) >= 4) as.numeric(args[4]) else 0.5

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

message("Loading data from ", input_file)
# Using data.table for speed with large files
df <- fread(input_file)

# Assume 'eid' is the identifier column
if (!"eid" %in% names(df)) {
  warning("'eid' column not found. QC will assume all columns are data if not specified otherwise.")
  protein_cols <- names(df)
} else {
  protein_cols <- setdiff(names(df), "eid")
}

message("Number of proteins: ", length(protein_cols))
message("Number of samples: ", nrow(df))

# 1. Missingness Check
message("Checking missingness...")

# Calculate missingness per sample
missing_sample <- df[, .(missing_frac = rowMeans(is.na(.SD))), .SDcols = protein_cols]
missing_sample[, eid := df$eid]

# Calculate missingness per protein
missing_protein <- df[, lapply(.SD, function(x) mean(is.na(x))), .SDcols = protein_cols]
missing_protein_long <- melt(missing_protein, variable.name = "protein", value.name = "missing_frac")

# Save stats
fwrite(missing_sample, file.path(output_dir, "missingness_per_sample.csv"))
fwrite(missing_protein_long, file.path(output_dir, "missingness_per_protein.csv"))

# Filter
samples_to_keep_idx <- which(missing_sample$missing_frac <= thresh_sample)
proteins_to_keep <- missing_protein_long[missing_frac <= thresh_protein, protein]

message("Samples failing QC: ", nrow(df) - length(samples_to_keep_idx))
message("Proteins failing QC: ", length(protein_cols) - length(proteins_to_keep))

df_clean <- df[samples_to_keep_idx, .SD, .SDcols = c("eid", as.character(proteins_to_keep))]

# 2. Outlier Detection (Simple Z-score check per protein)
message("Calculating Summary Stats...")

summary_stats <- df_clean[, lapply(.SD, function(x) {
  list(
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE)
  )
}), .SDcols = as.character(proteins_to_keep)]

# Reshaping summary stats for readability is complex with data.table in one go,
# but let's just output simple stats.
# A more robust approach for large data:
summary_long <- melt(df_clean, id.vars = "eid", measure.vars = as.character(proteins_to_keep)) %>%
  group_by(variable) %>%
  summarise(
    mean = mean(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    outliers_z4 = sum(abs((value - mean(value, na.rm = TRUE))/sd(value, na.rm = TRUE)) > 4, na.rm = TRUE)
  )

fwrite(summary_long, file.path(output_dir, "protein_summary_stats.csv"))

# Save Cleaned Data
clean_file <- file.path(output_dir, "olink_data_cleaned.csv")
fwrite(df_clean, clean_file)
message("Cleaned data saved to ", clean_file)

message("QC Complete.")
