#!/usr/bin/env python3
"""
Search SPARK Data Dictionary (Excel) for PGS phenotype matches.
Searches both variable names and definition/question text in each tab.

Output: prints results to stdout; redirect to file as needed.
Usage:
    python search_spark_phenotypes.py
    python search_spark_phenotypes.py > spark_search_results.txt
"""

import pandas as pd
import re
import os

SPARK_DICT = (
    "/expanse/projects/sebat1/s3/data/sebat/SPARK_phenotypes/"
    "SPARKDataRelease_2025-07-14_v16/"
    "Supplemental Information and Data Dictionary/SPARK Data Dictionary.xlsx"
)
SPARK_CSV_DIR = (
    "/expanse/projects/sebat1/s3/data/sebat/SPARK_phenotypes/"
    "SPARKDataRelease_2025-07-14_v16/"
)

# PGS phenotypes and search terms to match against SPARK variables/definitions
SEARCH_TERMS = {
    'adhd_2022':               [r'\badhd\b', r'attention.*deficit', r'hyperactiv'],
    'asd_ipsych_dbs':          [r'\basd\b', r'autism', r'autistic'],
    'bip_2024':                [r'bipolar', r'\bbip\b', r'manic'],
    'scz_2022':                [r'schiz', r'\bscz\b', r'psychosis'],
    'mdd_2025':                [r'\bmdd\b', r'depress', r'major.*depress'],
    'edu_2022':                [r'educat', r'years.*school', r'highest.*grade', r'grade.*complet'],
    'drinks_2022':             [r'drink', r'alcohol', r'\betoh\b'],
    'smoking_2022':            [r'smok', r'tobacco', r'cigarette', r'nicotine'],
    'iq_2018':                 [r'\biq\b', r'full.*scale', r'\bfsiq\b', r'intelligence', r'\bviq\b', r'\bpiq\b'],
    'height_2022':             [r'\bheight\b', r'\bstature\b'],
    'bmi_2018':                [r'\bbmi\b', r'body.mass.index'],
    'afb_2018':                [r'age.*first.*birth', r'first.*birth', r'parity', r'gravid'],
    'agesmk_2022':             [r'age.*smok', r'smok.*age', r'agesmk'],
    'cigperday_2022':          [r'cig.*per.*day', r'cigperday', r'cigarette.*day', r'num.*cig'],
    'smkces_2022':             [r'\bsmkces\b', r'quit.*smok', r'smoking.*cessation'],
    'haircolor_black_2025':    [r'hair.*col', r'hair.*color'],
    'haircolor_darkbrown_2025':[r'hair.*col', r'hair.*color'],
    'no2_2018':                [r'\bno2\b', r'nitrogen.dioxide', r'air.*pollut'],
    'pm25_2018':               [r'\bpm25\b', r'pm2\.5', r'particulate'],
}


def search_excel(path):
    """Search each tab of the data dictionary for PGS phenotype matches."""
    xl = pd.ExcelFile(path)
    print(f"Tabs found: {xl.sheet_names}\n")

    results = {}
    for sheet in xl.sheet_names:
        df = xl.parse(sheet, dtype=str)
        if 'variable' not in df.columns:
            continue
        def_col = [c for c in df.columns if 'defin' in c.lower() or 'question' in c.lower()]

        for pheno, terms in SEARCH_TERMS.items():
            for term in terms:
                var_hits = df[df['variable'].str.contains(term, case=False, na=False, regex=True)]['variable'].tolist()
                def_hits = []
                if def_col:
                    mask = df[def_col[0]].str.contains(term, case=False, na=False, regex=True)
                    def_hits = df[mask]['variable'].tolist()
                all_hits = list(set(var_hits + def_hits))
                if all_hits:
                    results.setdefault(pheno, {})[sheet] = all_hits[:8]
                    break

    return results


def search_csvs(csv_dir):
    """Search CSV file headers for height/bmi/weight (not in data dict)."""
    hits = {}
    for fname in sorted(os.listdir(csv_dir)):
        if not fname.endswith('.csv'):
            continue
        fpath = os.path.join(csv_dir, fname)
        try:
            header = open(fpath).readline().strip().split(',')
        except Exception:
            continue
        matched = [c for c in header if re.search(r'\b(height|weight|bmi|stature)\b', c, re.I)]
        if matched:
            hits[fname] = matched
    return hits


def main():
    print("=" * 60)
    print("PGS Phenotypes vs SPARK Data Dictionary")
    print("=" * 60)
    print(f"Dictionary: {SPARK_DICT}\n")

    results = search_excel(SPARK_DICT)

    print("=== Phenotypes found in Excel tabs ===\n")
    for pheno, sheet_hits in sorted(results.items()):
        print(f"{pheno}:")
        for sheet, vars_ in sheet_hits.items():
            print(f"  Tab {sheet!r}: {vars_}")
        print()

    not_found = [p for p in SEARCH_TERMS if p not in results]
    print("=== Not found in any tab ===")
    for p in not_found:
        print(f"  {p}")

    print("\n=== CSV files with height/bmi/weight columns ===")
    csv_hits = search_csvs(SPARK_CSV_DIR)
    if csv_hits:
        for fname, cols in csv_hits.items():
            print(f"  {fname}: {cols}")
    else:
        print("  None found.")


if __name__ == "__main__":
    main()
