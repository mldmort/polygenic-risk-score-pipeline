#!/usr/bin/env python3
"""
Extract observed phenotypes for SPARK and SSC samples and combine into a
single file aligned to the PGS sample list.

Output columns:
  sample_id, cohort, source, case_status, final_ancestry, sex,
  asd, adhd, bipolar, schizophrenia, depression,    # binary; SPARK + SSC(asd)
  iq,                                                # continuous; both cohorts
  height_cm, bmi,                                    # continuous; SSC only
  education                                          # categorical; SPARK only

Usage:
    python extract_phenotypes.py
    python extract_phenotypes.py --outfile /path/to/output.tsv
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path

# ── Paths ─────────────────────────────────────────────────────────────────────
PGS_MERGED   = "/expanse/projects/sebat1/s3/data/sebat/pgs_results/all_cohorts_merged.tsv"
SPARK_DIR    = Path("/expanse/projects/sebat1/s3/data/sebat/SPARK_phenotypes/SPARKDataRelease_2025-07-14_v16")
SSC_DIR      = Path("/expanse/projects/sebat1/s3/data/sebat/SSC_phenotypes/SSC_Version_15_Phenotype_Data_Set_9")
SSC_ID_MAP   = SSC_DIR / "SSC_IDs_Sanders.txt"
OUTFILE      = Path("/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/01_phenotypes/results/phenotypes_all_samples.tsv")


# ── Helpers ────────────────────────────────────────────────────────────────────
def cohort_label(source: str) -> str:
    return "SPARK" if source.startswith("spark") else "SSC"

def to_binary(series: pd.Series, true_val=None) -> pd.Series:
    """Convert True/False or non-empty ICD strings to 0/1, NaN for missing."""
    if true_val is not None:
        return series.apply(lambda x: 1 if x == true_val else (0 if pd.notna(x) and x != "" else np.nan))
    s = series.copy().replace("", np.nan)
    s = s.apply(lambda x: 1 if str(x).strip().lower() == "true"
                else (0 if str(x).strip().lower() == "false" else np.nan))
    return s

def to_icd_binary(series: pd.Series) -> pd.Series:
    """1 if any non-empty ICD code present, 0 if empty, NaN if truly missing."""
    return series.apply(lambda x: 1 if (pd.notna(x) and str(x).strip() != "") else 0).replace(-1, np.nan)

def to_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors='coerce')


# ── Load master sample list ────────────────────────────────────────────────────
def load_master(path: str) -> pd.DataFrame:
    print("Loading master sample list ...")
    df = pd.read_csv(path, sep="\t", dtype=str,
                     usecols=["sample_id", "source", "case_status", "final_ancestry", "sex"],
                     low_memory=False)
    df = df.replace(r'^\s*$', np.nan, regex=True)
    df["cohort"] = df["source"].apply(cohort_label)
    print(f"  Total samples: {len(df):,}  (SPARK: {(df.cohort=='SPARK').sum():,}  SSC: {(df.cohort=='SSC').sum():,})")
    return df


# ── SPARK phenotypes ───────────────────────────────────────────────────────────
def load_spark_phenotypes(spark_dir: Path) -> pd.DataFrame:
    print("\nExtracting SPARK phenotypes ...")

    # 1. Psychiatric diagnoses from basic_medical_screening
    bms = pd.read_csv(
        spark_dir / "basic_medical_screening-2025-07-14.csv",
        dtype=str, low_memory=False,
        usecols=["subject_sp_id", "asd", "behav_adhd", "mood_bipol", "schiz", "mood_dep"]
    ).rename(columns={"subject_sp_id": "sample_id",
                      "asd":           "asd",
                      "behav_adhd":    "adhd",
                      "mood_bipol":    "bipolar",
                      "schiz":         "schizophrenia",
                      "mood_dep":      "depression"})
    # asd uses True/False; other conditions use 1=present, NaN=absent per SPARK convention
    bms["asd"] = to_binary(bms["asd"])
    for col in ["adhd", "bipolar", "schizophrenia", "depression"]:
        # "1" => 1 (condition present); NaN => 0 (SPARK: null means absent, not missing)
        bms[col] = bms[col].apply(
            lambda x: 1 if str(x).strip() == "1" else 0
        )
    print(f"  basic_medical_screening: {len(bms):,} rows")

    # 2. IQ from iq.csv — take most recent valid record per subject
    iq = pd.read_csv(
        spark_dir / "iq-2025-07-14.csv",
        dtype=str, low_memory=False,
        usecols=["subject_sp_id", "test_year", "invalid", "fsiq_score"]
    ).rename(columns={"subject_sp_id": "sample_id"})
    iq["fsiq_score"] = to_numeric(iq["fsiq_score"])
    iq["test_year"]  = to_numeric(iq["test_year"])
    iq["invalid"]    = iq["invalid"].replace("", np.nan)
    # Keep valid records (invalid != "1") and take most recent, highest score
    iq_valid = iq[iq["invalid"] != "1"].copy()
    iq_best  = (iq_valid.sort_values(["sample_id", "test_year", "fsiq_score"],
                                      ascending=[True, False, False])
                         .drop_duplicates(subset="sample_id", keep="first")
                         [["sample_id", "fsiq_score"]]
                         .rename(columns={"fsiq_score": "iq"}))
    print(f"  iq: {len(iq_best):,} samples with valid IQ")

    # 3. Education from background_history_adult (adult probands / parents)
    edu = pd.read_csv(
        spark_dir / "background_history_adult-2025-07-14.csv",
        dtype=str, low_memory=False,
        usecols=["subject_sp_id", "highest_level_education"]
    ).rename(columns={"subject_sp_id": "sample_id",
                      "highest_level_education": "education"})
    edu["education"] = edu["education"].replace("", np.nan)
    edu = edu.drop_duplicates(subset="sample_id", keep="first")
    print(f"  background_history_adult (education): {edu['education'].notna().sum():,} non-missing")

    # Merge SPARK phenotypes
    spark = (bms.merge(iq_best, on="sample_id", how="outer")
                .merge(edu,     on="sample_id", how="outer"))
    # Add SSC-only columns as NaN
    spark["height_cm"] = np.nan
    spark["bmi"]       = np.nan
    print(f"  SPARK phenotype table: {len(spark):,} unique subjects")
    return spark


# ── SSC phenotypes ─────────────────────────────────────────────────────────────
def load_ssc_phenotypes(ssc_dir: Path, id_map_path: Path) -> pd.DataFrame:
    print("\nExtracting SSC phenotypes ...")
    proband_dir = ssc_dir / "Proband Data"

    # Build ID map: individual -> SS_RUID
    id_map = pd.read_csv(id_map_path, sep="\t", dtype=str,
                         usecols=["SS_RUID", "individual", "relation"])
    id_map = id_map[id_map["relation"] == "p1"][["individual", "SS_RUID"]].copy()
    id_map.columns = ["individual", "sample_id"]
    print(f"  ID map: {len(id_map):,} probands")

    # 1. ASD diagnosis from ssc_diagnosis.csv
    dx = pd.read_csv(proband_dir / "ssc_diagnosis.csv", dtype=str, low_memory=False,
                     usecols=["individual", "q1a_autism_spectrum_dx"])
    dx["asd"] = to_icd_binary(dx["q1a_autism_spectrum_dx"])
    dx = dx[["individual", "asd"]].drop_duplicates(subset="individual", keep="first")
    print(f"  ssc_diagnosis (asd): {len(dx):,} rows")

    # 2. IQ from ssc_core_descriptive.csv
    cd = pd.read_csv(proband_dir / "ssc_core_descriptive.csv", dtype=str, low_memory=False,
                     usecols=["individual", "ssc_diagnosis_full_scale_iq"])
    cd["iq"] = to_numeric(cd["ssc_diagnosis_full_scale_iq"])
    cd = cd[["individual", "iq"]].drop_duplicates(subset="individual", keep="first")
    print(f"  ssc_core_descriptive (iq): {cd['iq'].notna().sum():,} non-missing")

    # 3. Height and BMI from ssc_hwhc.csv
    hw = pd.read_csv(proband_dir / "ssc_hwhc.csv", dtype=str, low_memory=False,
                     usecols=["individual", "height", "bmi"])
    hw["height_cm"] = to_numeric(hw["height"])
    hw["bmi"]       = to_numeric(hw["bmi"])
    hw = hw[["individual", "height_cm", "bmi"]].drop_duplicates(subset="individual", keep="first")
    print(f"  ssc_hwhc (height/bmi): {hw['height_cm'].notna().sum():,} / {hw['bmi'].notna().sum():,} non-missing")

    # Merge SSC phenotypes on individual, then map to SS_RUID
    ssc = (dx.merge(cd, on="individual", how="outer")
             .merge(hw, on="individual", how="outer"))
    ssc = ssc.merge(id_map, on="individual", how="left")
    ssc = ssc.drop(columns="individual")

    # Add SPARK-only columns as NaN
    for col in ["adhd", "bipolar", "schizophrenia", "depression", "education"]:
        ssc[col] = np.nan
    print(f"  SSC phenotype table: {len(ssc):,} unique probands")
    return ssc


# ── Main ───────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--outfile", default=str(OUTFILE))
    args = parser.parse_args()

    outfile = Path(args.outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    master = load_master(PGS_MERGED)
    spark_pheno = load_spark_phenotypes(SPARK_DIR)
    ssc_pheno   = load_ssc_phenotypes(SSC_DIR, SSC_ID_MAP)

    # Combine phenotype tables
    pheno = pd.concat([spark_pheno, ssc_pheno], ignore_index=True)

    # Merge with master (left join to keep all PGS samples)
    out_cols = ["sample_id", "cohort", "source", "case_status", "final_ancestry", "sex",
                "asd", "adhd", "bipolar", "schizophrenia", "depression",
                "iq", "height_cm", "bmi", "education"]

    result = master.merge(pheno, on="sample_id", how="left")
    result = result[out_cols]

    # Convert binary columns to nullable integer (Int64 supports NaN with integer display)
    for col in ["asd", "adhd", "bipolar", "schizophrenia", "depression"]:
        result[col] = result[col].astype("Int64")

    result.to_csv(outfile, sep="\t", index=False)

    print(f"\n{'='*55}")
    print(f"Output written to: {outfile}")
    print(f"Total samples: {len(result):,}")
    print(f"\nNon-missing counts per phenotype:")
    pheno_cols = ["asd", "adhd", "bipolar", "schizophrenia", "depression",
                  "iq", "height_cm", "bmi", "education"]
    for col in pheno_cols:
        n = result[col].notna().sum()
        spark_n = result[result["cohort"]=="SPARK"][col].notna().sum()
        ssc_n   = result[result["cohort"]=="SSC"][col].notna().sum()
        print(f"  {col:20s}: {n:6,} total  (SPARK: {spark_n:6,}  SSC: {ssc_n:6,})")


if __name__ == "__main__":
    main()
