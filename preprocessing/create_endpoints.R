# create_endpoints.R
library(tidyverse)
library(lubridate)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript create_endpoints.R <input_file> <output_file> [lag_years]")
}

input_file <- args[1]
output_file <- args[2]
lag_years <- if (length(args) >= 3) as.numeric(args[3]) else 2.0

message("Loading data from ", input_file)
df <- read_csv(input_file, show_col_types = FALSE)

# Convert dates
date_cols <- c("date_baseline", "date_cancer", "date_death", "date_censoring")
for (col in date_cols) {
  if (col %in% names(df)) {
    df[[col]] <- as.Date(df[[col]])
  }
}

message("Processing endpoints with ", lag_years, " year lag...")

# 1. Start Date
df$date_start_followup <- df$date_baseline + years(lag_years)

# Helper function to get min date ignoring NAs, but returning NA if all are NA
min_date <- function(...) {
  x <- list(...)
  # Use pmin for element-wise minimum
  do.call(pmin, c(x, list(na.rm = TRUE)))
}

# 2. All Cause Cancer Endpoint
# Candidates
d_cancer <- df$date_cancer
d_death <- if("date_death" %in% names(df)) df$date_death else rep(as.Date(NA), nrow(df))
d_censor <- if("date_censoring" %in% names(df)) df$date_censoring else rep(as.Date(NA), nrow(df))

# Calculate end date
# We use pmin. If all are NA, pmin returns NA.
df$end_date_cancer <- pmin(d_cancer, d_death, d_censor, na.rm = TRUE)

# Calculate Time and Status
# Logic:
# If end_date < start_date: Exclude (Event/Censor in lag period)
# Else: Time = end_date - start_date
# Status = 1 if end_date == date_cancer (and not NA)

# Initialize
df$time_cancer_years <- NA_real_
df$status_cancer <- 0

valid_mask <- !is.na(df$end_date_cancer) & !is.na(df$date_start_followup) & (df$end_date_cancer >= df$date_start_followup)

# Calculate time (in years)
df$time_cancer_years[valid_mask] <- as.numeric(difftime(df$end_date_cancer[valid_mask], df$date_start_followup[valid_mask], units = "days")) / 365.25

# Calculate status
# Status is 1 if the effective end date is the cancer date
# Handle NAs correctly: if date_cancer is NA, it can't be equal to end_date (unless end_date is NA, which is not valid_mask)
is_event <- !is.na(df$date_cancer) & (df$end_date_cancer == df$date_cancer)
df$status_cancer[valid_mask & is_event] <- 1

# 3. Death by Cancer
if ("is_cancer_death" %in% names(df)) {
  message("Calculating death-by-cancer endpoints...")

  # End date is min(death, censor) - cancer diagnosis doesn't censor death
  df$end_date_death <- pmin(d_death, d_censor, na.rm = TRUE)

  valid_mask_death <- !is.na(df$end_date_death) & !is.na(df$date_start_followup) & (df$end_date_death >= df$date_start_followup)

  df$time_death_cancer_years <- NA_real_
  df$status_death_cancer <- 0

  df$time_death_cancer_years[valid_mask_death] <- as.numeric(difftime(df$end_date_death[valid_mask_death], df$date_start_followup[valid_mask_death], units = "days")) / 365.25

  # Event: Death AND is_cancer_death
  is_death_event <- !is.na(df$date_death) & (df$end_date_death == df$date_death) & (df$is_cancer_death == 1)
  df$status_death_cancer[valid_mask_death & is_death_event] <- 1
}

# Filter out excluded rows (where time is NA for the main outcome)
df_final <- df %>% filter(!is.na(time_cancer_years))

message("Original samples: ", nrow(df))
message("Samples after lag exclusions: ", nrow(df_final))

write_csv(df_final, output_file)
message("Saved to ", output_file)
