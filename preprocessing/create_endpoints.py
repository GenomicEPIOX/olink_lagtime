import pandas as pd
import numpy as np
import argparse

def create_lagged_endpoints(input_file, output_file, lag_years=2):
    """
    Create survival analysis endpoints with lag-time adjustment.

    Args:
        input_file (str): Path to CSV with columns:
                          eid, date_baseline, date_cancer, date_death, cause_death, date_censoring
        output_file (str): Path to save processed data.
        lag_years (float): Number of years to lag the start of follow-up.
    """

    print(f"Processing endpoints with {lag_years} year lag...")
    df = pd.read_csv(input_file)

    # Convert date columns to datetime
    date_cols = ['date_baseline', 'date_cancer', 'date_death', 'date_censoring']
    for col in date_cols:
        if col in df.columns:
            df[col] = pd.to_datetime(df[col], errors='coerce')

    # Define start of follow-up
    # Lag time logic: We ignore events happening before baseline + lag.
    # We might also exclude individuals who had the event before this new start time.

    # 1. Start Date = Baseline + Lag
    df['date_start_followup'] = df['date_baseline'] + pd.DateOffset(years=lag_years)

    # 2. Endpoint: All Cause Cancer
    # Event: date_cancer
    # Censor: min(date_death, date_censoring)

    # Determine first event or censoring time
    # If date_cancer exists, that's the event date.
    # Otherwise, it's censored at death or administrative end.

    def calculate_status_and_time(row, event_col, event_name):
        start_date = row['date_start_followup']
        event_date = row[event_col]
        death_date = row['date_death'] if 'date_death' in row else pd.NaT
        censor_date = row['date_censoring'] if 'date_censoring' in row else pd.NaT

        # Determine effective end date
        # Candidates: event_date, death_date, censor_date
        # We take the earliest valid date that is >= start_date

        candidates = []
        if pd.notnull(event_date): candidates.append((event_date, 1)) # 1 = Event
        if pd.notnull(death_date): candidates.append((death_date, 2)) # 2 = Death (competing or censoring depending on analysis)
        if pd.notnull(censor_date): candidates.append((censor_date, 0)) # 0 = Censored

        if not candidates:
            return None, None # Missing data

        # Sort by date
        candidates.sort(key=lambda x: x[0])

        first_date, type_code = candidates[0]

        # Check if this date is before the lagged start time
        if first_date < start_date:
            # The event/death/censoring happened during the lag period.
            # Usually we exclude these participants from analysis as they are not "at risk" starting at t+lag
            # without having had the event already.
            return -1, -1

        # Calculate time in years
        days_diff = (first_date - start_date).days
        years_diff = days_diff / 365.25

        # Define status for the specific endpoint
        # If we are looking for cancer (event_name='cancer'):
        # status = 1 if type_code == 1 (cancer)
        # status = 0 otherwise (death or censored)

        status = 1 if type_code == 1 else 0

        return years_diff, status

    # Apply for Cancer
    print("Calculating cancer endpoints...")
    # This applies a function row-wise. For large datasets, vectorization is preferred.
    # Vectorized approach logic:
    # effective_end = min(date_cancer, date_death, date_censoring)
    # exclude if effective_end < date_start_followup
    # status = 1 if date_cancer == effective_end else 0
    # time = effective_end - date_start_followup

    # Let's do vectorized for speed and clarity

    # Fill NaTs with a far future date for min calculation
    future_date = pd.Timestamp.max

    d_cancer = df['date_cancer'].fillna(future_date)
    d_death = df['date_death'].fillna(future_date) if 'date_death' in df.columns else pd.Series([future_date]*len(df))
    d_censor = df['date_censoring'].fillna(future_date) if 'date_censoring' in df.columns else pd.Series([future_date]*len(df))

    # Find minimum date
    df['end_date_cancer'] = pd.concat([d_cancer, d_death, d_censor], axis=1).min(axis=1)

    # Exclusions: End date < Start date (Event/Censor occurred during lag)
    # Or End date is Future (meaning no data at all)
    mask_valid = (df['end_date_cancer'] >= df['date_start_followup']) & (df['end_date_cancer'] != future_date)

    # Calculate Time
    df['time_cancer_years'] = np.nan
    df.loc[mask_valid, 'time_cancer_years'] = (df.loc[mask_valid, 'end_date_cancer'] - df.loc[mask_valid, 'date_start_followup']).dt.days / 365.25

    # Calculate Status
    df['status_cancer'] = 0
    # Status is 1 if end_date equals cancer date
    mask_event = (df['end_date_cancer'] == df['date_cancer'])
    df.loc[mask_valid & mask_event, 'status_cancer'] = 1

    # Set invalid to NaN
    df.loc[~mask_valid, ['time_cancer_years', 'status_cancer']] = np.nan

    # Death by Cancer Endpoint
    # We need a column 'cause_of_death_is_cancer' (boolean)
    # Assuming user provides this or we derive it from ICD10.
    # Let's assume input has 'is_cancer_death' (0/1)

    if 'is_cancer_death' in df.columns:
        print("Calculating death-by-cancer endpoints...")
        # Event is Death AND is_cancer_death == 1
        # Otherwise censored at death (if other cause) or censor date

        # Re-eval end date (cancer diagnosis doesn't stop follow up for death, unless specified)
        # So we look at death vs censor
        df['end_date_death'] = pd.concat([d_death, d_censor], axis=1).min(axis=1)

        mask_valid_death = (df['end_date_death'] >= df['date_start_followup']) & (df['end_date_death'] != future_date)

        df['time_death_cancer_years'] = np.nan
        df.loc[mask_valid_death, 'time_death_cancer_years'] = (df.loc[mask_valid_death, 'end_date_death'] - df.loc[mask_valid_death, 'date_start_followup']).dt.days / 365.25

        df['status_death_cancer'] = 0
        mask_death_event = (df['end_date_death'] == df['date_death']) & (df['is_cancer_death'] == 1)
        df.loc[mask_valid_death & mask_death_event, 'status_death_cancer'] = 1

        df.loc[~mask_valid_death, ['time_death_cancer_years', 'status_death_cancer']] = np.nan

    # Filter out excluded rows (where time is NaN)
    df_final = df.dropna(subset=['time_cancer_years'])

    print(f"Original samples: {len(df)}")
    print(f"Samples after lag exclusions: {len(df_final)}")

    df_final.to_csv(output_file, index=False)
    print(f"Saved to {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--lag", type=float, default=2.0)
    args = parser.parse_args()

    create_lagged_endpoints(args.input, args.output, args.lag)
