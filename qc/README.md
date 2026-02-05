# Quality Control for Olink Protein Data

This directory contains scripts to perform Quality Control (QC) on Olink protein data extracted from the UK Biobank.

## Scripts

### 1. Python (`qc_olink.py`)
**Dependencies:** `pandas`, `numpy`

**Usage:**
```bash
python qc_olink.py --input <path_to_csv> --output_dir <path_to_output> --thresh_sample 0.5 --thresh_protein 0.5
```

### 2. R (`qc_olink.R`)
**Dependencies:** `tidyverse`, `data.table`

**Usage:**
```bash
Rscript qc_olink.R <path_to_csv> <path_to_output> 0.5 0.5
```

## QC Metrics and Steps

1.  **Missingness Check**:
    *   **Per Sample**: Calculates the fraction of missing values for each participant across all proteins. Samples with missingness > `thresh_sample` (default 50%) are removed.
    *   **Per Protein**: Calculates the fraction of missing values for each protein across all participants. Proteins with missingness > `thresh_protein` (default 50%) are removed.

2.  **Outlier Detection**:
    *   Calculates Z-scores for each protein.
    *   Counts values with |Z| > 4 as potential outliers.
    *   Generates a report of outlier counts per protein.

3.  **Distribution Checks**:
    *   Calculates summary statistics (mean, SD, min, max) for each protein.

## Output Files

*   `missingness_per_sample.csv`: Fraction of missing data per sample.
*   `missingness_per_protein.csv`: Fraction of missing data per protein.
*   `protein_summary_stats.csv`: Summary statistics and outlier counts.
*   `olink_data_cleaned.csv`: The QC'd dataset ready for analysis.
