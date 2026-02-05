import pandas as pd
import numpy as np
import argparse
import os

def qc_olink(input_file, output_dir, missing_threshold_sample=0.5, missing_threshold_protein=0.5):
    """
    Perform Quality Control on Olink protein data.

    Args:
        input_file (str): Path to the CSV file containing Olink data.
                          Assumes 'eid' column and protein columns.
        output_dir (str): Directory to save QC results.
        missing_threshold_sample (float): Max fraction of missing data allowed per sample.
        missing_threshold_protein (float): Max fraction of missing data allowed per protein.
    """

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    print(f"Loading data from {input_file}...")
    # Adjust sep if necessary, e.g., sep=',' or sep='\t'
    try:
        df = pd.read_csv(input_file)
    except Exception as e:
        print(f"Error loading file: {e}")
        return

    # Assume 'eid' is the identifier
    if 'eid' in df.columns:
        df = df.set_index('eid')
    else:
        print("Warning: 'eid' column not found. Using index as identifier.")

    # Identify protein columns (assuming all non-eid columns are proteins for now)
    # In practice, you might filter by a prefix or list.
    protein_cols = df.columns
    print(f"Number of proteins found: {len(protein_cols)}")
    print(f"Number of samples found: {len(df)}")

    # 1. Missingness Check
    print("Checking missingness...")
    missing_sample = df.isnull().mean(axis=1)
    missing_protein = df.isnull().mean(axis=0)

    # Save missingness stats
    missing_sample.to_csv(os.path.join(output_dir, "missingness_per_sample.csv"))
    missing_protein.to_csv(os.path.join(output_dir, "missingness_per_protein.csv"))

    # Filter
    samples_to_keep = missing_sample[missing_sample <= missing_threshold_sample].index
    proteins_to_keep = missing_protein[missing_protein <= missing_threshold_protein].index

    print(f"Samples failing QC (> {missing_threshold_sample*100}% missing): {len(df) - len(samples_to_keep)}")
    print(f"Proteins failing QC (> {missing_threshold_protein*100}% missing): {len(df.columns) - len(proteins_to_keep)}")

    df_clean = df.loc[samples_to_keep, proteins_to_keep]

    # 2. Outlier Detection (Z-score > 4 or similar)
    # Calculating Z-scores
    print("Calculating Z-scores...")
    z_scores = (df_clean - df_clean.mean()) / df_clean.std()

    # Count outliers per protein
    outliers_per_protein = (z_scores.abs() > 4).sum()
    outliers_per_protein.to_csv(os.path.join(output_dir, "outliers_count_per_protein.csv"))

    # 3. Distribution Check (Summary Stats)
    summary_stats = df_clean.describe().transpose()
    summary_stats.to_csv(os.path.join(output_dir, "protein_summary_stats.csv"))

    # Save cleaned data
    output_clean_file = os.path.join(output_dir, "olink_data_cleaned.csv")
    df_clean.to_csv(output_clean_file)
    print(f"Cleaned data saved to {output_clean_file}")

    print("QC Complete.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="QC for Olink Data")
    parser.add_argument("--input", required=True, help="Input CSV file")
    parser.add_argument("--output_dir", required=True, help="Output directory for QC results")
    parser.add_argument("--thresh_sample", type=float, default=0.5, help="Missingness threshold for samples")
    parser.add_argument("--thresh_protein", type=float, default=0.5, help="Missingness threshold for proteins")

    args = parser.parse_args()

    qc_olink(args.input, args.output_dir, args.thresh_sample, args.thresh_protein)
