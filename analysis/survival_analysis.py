import pandas as pd
import numpy as np
import argparse
import os
from lifelines import CoxPHFitter
from joblib import Parallel, delayed

def run_cox_model(df, protein, duration_col, event_col, covariates):
    """
    Run Cox PH model for a single protein.
    """
    cph = CoxPHFitter()

    # Prepare data subset
    cols_to_use = [protein, duration_col, event_col] + covariates
    data_subset = df[cols_to_use].dropna()

    if len(data_subset) < 10 or data_subset[event_col].sum() < 5:
        # Too few events or samples
        return None

    try:
        cph.fit(data_subset, duration_col=duration_col, event_col=event_col)
        summary = cph.summary.loc[protein]
        return {
            'protein': protein,
            'hr': np.exp(summary['coef']),
            'coef': summary['coef'],
            'se': summary['se(coef)'],
            'p_value': summary['p'],
            'ci_lower': np.exp(summary['coef'] - 1.96 * summary['se(coef)']),
            'ci_upper': np.exp(summary['coef'] + 1.96 * summary['se(coef)']),
            'n': len(data_subset),
            'n_events': data_subset[event_col].sum()
        }
    except Exception as e:
        # Convergence errors etc.
        return {'protein': protein, 'error': str(e)}

def survival_analysis(input_file, output_file, covariates, protein_list_file=None):
    print("Loading data...")
    df = pd.read_csv(input_file)

    # Identify proteins
    # Assuming proteins are all columns not in covariates/id/outcome
    # Better to provide a list.
    # If list not provided, we try to guess or use all except known cols.

    known_cols = ['eid', 'time_cancer_years', 'status_cancer', 'time_death_cancer_years', 'status_death_cancer'] + covariates
    # Also ignore date columns if present

    if protein_list_file:
        with open(protein_list_file, 'r') as f:
            proteins = [line.strip() for line in f if line.strip()]
    else:
        # Heuristic: columns starting with 'OID' or 'p' or just all others
        # For safety, let's assume the user wants us to run on 'all other numeric columns'
        # But this is risky. Let's assume columns starting with 'Assay' or similar if typical Olink,
        # or just everything else.
        proteins = [c for c in df.columns if c not in known_cols and df[c].dtype in [np.float64, np.int64]]

    print(f"Found {len(proteins)} proteins to analyze.")

    # Analysis 1: Cancer Incidence
    print("Running Cox models for Cancer Incidence...")
    results = Parallel(n_jobs=-1)(delayed(run_cox_model)(
        df, p, 'time_cancer_years', 'status_cancer', covariates
    ) for p in proteins)

    # Filter Nones
    results = [r for r in results if r is not None]

    results_df = pd.DataFrame(results)
    if not results_df.empty:
        results_df.to_csv(output_file.replace('.csv', '_incidence.csv'), index=False)
        print(f"Incidence results saved to {output_file.replace('.csv', '_incidence.csv')}")

    # Analysis 2: Cancer Death (if columns exist)
    if 'status_death_cancer' in df.columns:
        print("Running Cox models for Cancer Death...")
        results_death = Parallel(n_jobs=-1)(delayed(run_cox_model)(
            df, p, 'time_death_cancer_years', 'status_death_cancer', covariates
        ) for p in proteins)

        results_death = [r for r in results_death if r is not None]
        results_death_df = pd.DataFrame(results_death)

        if not results_death_df.empty:
            results_death_df.to_csv(output_file.replace('.csv', '_death.csv'), index=False)
            print(f"Death results saved to {output_file.replace('.csv', '_death.csv')}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True) # Base name
    parser.add_argument("--covariates", default="age,sex_f31_0_0,bmi") # Example
    parser.add_argument("--proteins", help="File with list of proteins")

    args = parser.parse_args()
    covs = args.covariates.split(',')

    survival_analysis(args.input, args.output, covs, args.proteins)
