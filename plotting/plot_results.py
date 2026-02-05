import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import os

def plot_volcano(df, output_file):
    """
    Volcano plot: x = log(HR), y = -log10(P)
    """
    plt.figure(figsize=(10, 8))

    # Calculate log HR if not present
    if 'log_hr' not in df.columns:
        # Assuming 'hr' or 'estimate' column
        col = 'hr' if 'hr' in df.columns else 'estimate'
        df['log_hr'] = np.log(df[col])

    # Calculate -log10 p
    p_col = 'p_value' if 'p_value' in df.columns else 'p.value'
    df['neg_log_p'] = -np.log10(df[p_col])

    # Color significant points
    # Bonferroni threshold
    bonferroni = -np.log10(0.05 / len(df))

    sns.scatterplot(data=df, x='log_hr', y='neg_log_p', alpha=0.6, edgecolor=None)

    # Add threshold line
    plt.axhline(bonferroni, color='r', linestyle='--', label='Bonferroni (0.05)')
    plt.xlabel('Log Hazard Ratio')
    plt.ylabel('-Log10 P-value')
    plt.title('Volcano Plot of Protein Associations')
    plt.legend()

    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Saved volcano plot to {output_file}")

def plot_forest(df, output_file, top_n=20):
    """
    Forest plot for top significant proteins.
    """
    p_col = 'p_value' if 'p_value' in df.columns else 'p.value'
    hr_col = 'hr' if 'hr' in df.columns else 'estimate'
    lower_col = 'ci_lower' if 'ci_lower' in df.columns else 'conf.low'
    upper_col = 'ci_upper' if 'ci_upper' in df.columns else 'conf.high'

    # Sort by p-value
    df_sorted = df.sort_values(p_col).head(top_n)

    plt.figure(figsize=(8, len(df_sorted) * 0.4 + 2))

    # Plot points and error bars
    y_pos = range(len(df_sorted))
    plt.errorbar(df_sorted[hr_col], y_pos,
                 xerr=[df_sorted[hr_col] - df_sorted[lower_col], df_sorted[upper_col] - df_sorted[hr_col]],
                 fmt='o', color='black', ecolor='gray', capsize=3)

    plt.yticks(y_pos, df_sorted['protein'])
    plt.axvline(1, color='red', linestyle='--')
    plt.xlabel('Hazard Ratio (95% CI)')
    plt.title(f'Top {top_n} Associated Proteins')

    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()
    print(f"Saved forest plot to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="Input results CSV")
    parser.add_argument("--output_prefix", required=True, help="Prefix for output plots")

    args = parser.parse_args()

    df = pd.read_csv(args.input)

    plot_volcano(df, f"{args.output_prefix}_volcano.png")
    plot_forest(df, f"{args.output_prefix}_forest.png")
