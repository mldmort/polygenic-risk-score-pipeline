#!/usr/bin/env python3
"""
Search SSC phenotype CSV headers for PGS phenotype matches.
Walks all subfolders (Proband Data, Father Data, Mother Data, etc.)
and searches column names of each non-empty CSV file.

Output: prints results to stdout; redirect to file as needed.
Usage:
    python search_ssc_phenotypes.py
    python search_ssc_phenotypes.py > ssc_search_results.txt
"""

import os
import re

SSC_BASE = (
    "/expanse/projects/sebat1/s3/data/sebat/SSC_phenotypes/"
    "SSC_Version_15_Phenotype_Data_Set_9"
)

# PGS phenotypes and search terms to match against SSC column names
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
    'height_2022':             [r'\bheight\b', r'\bht\b', r'stature'],
    'bmi_2018':                [r'\bbmi\b', r'body.mass'],
    'afb_2018':                [r'age.*first.*birth', r'first.*birth', r'parity', r'gravid'],
    'agesmk_2022':             [r'age.*smok', r'smok.*age', r'agesmk'],
    'cigperday_2022':          [r'cig.*day', r'cigperday', r'cigarette.*day'],
    'smkces_2022':             [r'\bsmkces\b', r'quit.*smok', r'smoking.*cessation'],
    'haircolor_black_2025':    [r'hair.*col', r'hair.*color'],
    'haircolor_darkbrown_2025':[r'hair.*col', r'hair.*color'],
    'no2_2018':                [r'\bno2\b', r'nitrogen', r'air.*pollut'],
    'pm25_2018':               [r'\bpm25\b', r'pm2\.5', r'particulate'],
}


def collect_csv_files(base_dir):
    """Walk directory tree and return list of (fpath, subfolder, fname) for non-empty CSVs."""
    csv_files = []
    for root, dirs, files in os.walk(base_dir):
        subfolder = os.path.relpath(root, base_dir)
        for f in files:
            if f.endswith('.csv'):
                fpath = os.path.join(root, f)
                if os.path.getsize(fpath) > 0:
                    csv_files.append((fpath, subfolder, f))
    return csv_files


def search_headers(csv_files):
    """Search column headers of each CSV for PGS phenotype matches."""
    results = {}
    for fpath, subfolder, fname in csv_files:
        try:
            header = open(fpath).readline().strip().split(',')
        except Exception:
            continue
        for pheno, terms in SEARCH_TERMS.items():
            for term in terms:
                hits = [c for c in header if re.search(term, c, re.IGNORECASE)]
                if hits:
                    results.setdefault(pheno, []).append((subfolder, fname, hits[:6]))
                    break
    return results


def main():
    print("=" * 60)
    print("PGS Phenotypes vs SSC CSV Headers")
    print("=" * 60)
    print(f"SSC base dir: {SSC_BASE}\n")

    csv_files = collect_csv_files(SSC_BASE)
    print(f"Total non-empty CSV files found: {len(csv_files)}\n")

    results = search_headers(csv_files)

    print("=== PGS Phenotypes found in SSC CSV headers ===\n")
    for pheno, matches in sorted(results.items()):
        print(f"{pheno}:")
        for subfolder, fname, cols in matches:
            print(f"  [{subfolder}] {fname}: {cols}")
        print()

    not_found = [p for p in SEARCH_TERMS if p not in results]
    print("=== Not found ===")
    for p in not_found:
        print(f"  {p}")


if __name__ == "__main__":
    main()
