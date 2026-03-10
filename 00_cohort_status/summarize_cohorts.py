#!/usr/bin/env python3
"""
Cohort status summary for PGS workflow.
Produces summary tables for: SPARK and SSC cohorts
  - Sample counts per source batch
  - Case/control breakdown per cohort
  - Ancestry breakdown per cohort
  - Cross-tabulation: cohort x case_status x ancestry
"""

import pandas as pd
import argparse
from pathlib import Path

DATA = "/expanse/projects/sebat1/s3/data/sebat/pgs_results/all_cohorts_merged.tsv"
OUTDIR = Path("/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/00_cohort_status/results")

def cohort_label(source: str) -> str:
    """Collapse batch-level sources into top-level cohort."""
    if source.startswith("spark"):
        return "SPARK"
    elif source.startswith("ssc"):
        return "SSC"
    return source

def clean_field(series: pd.Series) -> pd.Series:
    """Replace empty-string and whitespace-only values with NaN."""
    return series.replace(r'^\s*$', pd.NA, regex=True)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", default=DATA)
    parser.add_argument("--outdir", default=str(OUTDIR))
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"Loading data from {args.data} ...")
    df = pd.read_csv(args.data, sep="\t", dtype=str, low_memory=False)

    # Clean key columns
    for col in ["case_status", "final_ancestry", "source", "sex"]:
        df[col] = clean_field(df[col])

    # Add cohort column
    df["cohort"] = df["source"].map(cohort_label)

    total = len(df)
    print(f"Total samples: {total:,}")

    # ---------------------------------------------------------------
    # Table 1: Sample counts per source batch
    # ---------------------------------------------------------------
    t1 = (df.groupby(["cohort", "source"], dropna=False)
            .size()
            .reset_index(name="n_samples"))
    t1.to_csv(outdir / "01_samples_per_source.tsv", sep="\t", index=False)
    print("\n--- Table 1: Samples per source batch ---")
    print(t1.to_string(index=False))

    # ---------------------------------------------------------------
    # Table 2: Case/control breakdown per cohort
    # ---------------------------------------------------------------
    t2 = (df.groupby(["cohort", "case_status"], dropna=False)
            .size()
            .unstack(fill_value=0)
            .reset_index())
    t2.to_csv(outdir / "02_case_control_per_cohort.tsv", sep="\t", index=False)
    print("\n--- Table 2: Case/control per cohort ---")
    print(t2.to_string(index=False))

    # ---------------------------------------------------------------
    # Table 3: Ancestry breakdown per cohort (using final_ancestry)
    # ---------------------------------------------------------------
    t3 = (df.groupby(["cohort", "final_ancestry"], dropna=False)
            .size()
            .unstack(fill_value=0)
            .reset_index())
    t3.to_csv(outdir / "03_ancestry_per_cohort.tsv", sep="\t", index=False)
    print("\n--- Table 3: Ancestry per cohort ---")
    print(t3.to_string(index=False))

    # ---------------------------------------------------------------
    # Table 4: Full cross-tab cohort x case_status x ancestry
    # ---------------------------------------------------------------
    t4 = (df.groupby(["cohort", "final_ancestry", "case_status"], dropna=False)
            .size()
            .reset_index(name="n_samples"))
    t4.to_csv(outdir / "04_cohort_x_ancestry_x_case.tsv", sep="\t", index=False)
    print("\n--- Table 4: Cohort x Ancestry x Case status ---")
    print(t4.to_string(index=False))

    # ---------------------------------------------------------------
    # Table 5: Sex breakdown per cohort
    # ---------------------------------------------------------------
    t5 = (df.groupby(["cohort", "sex"], dropna=False)
            .size()
            .unstack(fill_value=0)
            .reset_index())
    t5.to_csv(outdir / "05_sex_per_cohort.tsv", sep="\t", index=False)
    print("\n--- Table 5: Sex per cohort ---")
    print(t5.to_string(index=False))

    # ---------------------------------------------------------------
    # Table 6: Samples with ALL key fields present
    #          (case_status, final_ancestry, sex)
    # ---------------------------------------------------------------
    complete = df.dropna(subset=["case_status", "final_ancestry", "sex"])
    t6 = (complete.groupby(["cohort", "final_ancestry", "case_status"], dropna=False)
                  .size()
                  .reset_index(name="n_samples"))
    t6.to_csv(outdir / "06_complete_cases_cohort_x_ancestry_x_case.tsv", sep="\t", index=False)
    print(f"\n--- Table 6: Complete cases (case_status + ancestry + sex present): {len(complete):,} / {total:,} ---")
    print(t6.to_string(index=False))

    print(f"\nAll tables written to {outdir}")

if __name__ == "__main__":
    main()
