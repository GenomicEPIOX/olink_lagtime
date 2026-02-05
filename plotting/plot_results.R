# plot_results.R
library(tidyverse)
library(ggplot2)
library(ggrepel)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript plot_results.R <input_csv> <output_prefix>")
}

input_file <- args[1]
output_prefix <- args[2]

message("Loading results from ", input_file)
df <- read_csv(input_file, show_col_types = FALSE)

# Normalize column names
if ("estimate" %in% names(df)) df <- rename(df, hr = estimate)
if ("p.value" %in% names(df)) df <- rename(df, p_value = p.value)
if ("conf.low" %in% names(df)) df <- rename(df, ci_lower = conf.low)
if ("conf.high" %in% names(df)) df <- rename(df, ci_upper = conf.high)

# 1. Volcano Plot
message("Creating Volcano Plot...")
df$log_hr <- log(df$hr)
df$neg_log_p <- -log10(df$p_value)
bonferroni <- -log10(0.05 / nrow(df))

p_volcano <- ggplot(df, aes(x = log_hr, y = neg_log_p)) +
  geom_point(alpha = 0.6, aes(color = neg_log_p > bonferroni)) +
  geom_hline(yintercept = bonferroni, linetype = "dashed", color = "red") +
  labs(title = "Volcano Plot of Protein Associations",
       x = "Log Hazard Ratio",
       y = "-Log10 P-value",
       color = "Significant") +
  theme_minimal()

ggsave(paste0(output_prefix, "_volcano.png"), p_volcano, width = 8, height = 6)

# 2. Forest Plot (Top 20)
message("Creating Forest Plot...")
top_20 <- df %>%
  arrange(p_value) %>%
  head(20)

p_forest <- ggplot(top_20, aes(x = hr, y = reorder(protein, -p_value))) +
  geom_point() +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  labs(title = "Top 20 Associated Proteins",
       x = "Hazard Ratio (95% CI)",
       y = "Protein") +
  theme_minimal()

ggsave(paste0(output_prefix, "_forest.png"), p_forest, width = 8, height = 10)

message("Plots saved.")
