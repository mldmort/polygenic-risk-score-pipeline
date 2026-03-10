#!/usr/bin/env python3
"""
Convert COJO .ma files to PRS-CSx input format.
COJO:    SNP  A1  A2  freq  b   se  p   N
PRSCSx:  SNP  A1  A2  BETA  SE
"""
import sys
from pathlib import Path

SUMSTATS_DIR = Path("/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/02_sumstats/input")
OUT_DIR = Path("/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/04_prscsx/input")
OUT_DIR.mkdir(exist_ok=True)

# Files to convert: (input .ma, output name)
files = [
    ("scz_2022_eur.ma",     "scz_eur.txt"),
    ("scz_2022_afr.ma",     "scz_afr.txt"),
    ("scz_2022_eas.ma",     "scz_eas.txt"),
    ("scz_2022_amr.ma",     "scz_amr.txt"),
    ("scz_2022_primary.ma", "scz_primary.txt"),
]

for ma_file, out_name in files:
    inpath = SUMSTATS_DIR / ma_file
    outpath = OUT_DIR / out_name
    if not inpath.exists():
        print(f"  [SKIP] {ma_file} not found")
        continue

    n_lines = 0
    with open(inpath) as fin, open(outpath, "w") as fout:
        header = fin.readline()  # SNP A1 A2 freq b se p N
        fout.write("SNP\tA1\tA2\tBETA\tSE\n")
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            # cols: 0=SNP 1=A1 2=A2 3=freq 4=b 5=se 6=p 7=N
            fout.write(f"{parts[0]}\t{parts[1]}\t{parts[2]}\t{parts[4]}\t{parts[5]}\n")
            n_lines += 1
    print(f"  [Done] {ma_file} -> {out_name}: {n_lines:,} variants")

print("\nAll conversions complete.")
