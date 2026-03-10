#!/usr/bin/env python3
"""
Convert GWAS summary statistics to COJO format for SBayesRC.
COJO format: SNP  A1  A2  freq  b  se  p  N

Usage:
  python wrangle.py [--sources sources.yaml] [--raw-dir ../resources/raw_GWAS]
                   [--out-dir input] [--id scz_2022_eas] [--list]
"""
import argparse
import math
import subprocess
import sys
from pathlib import Path

import polars as pl
import yaml


def load_sources(yaml_path: Path):
    with open(yaml_path) as f:
        return yaml.safe_load(f)["sources"]


STRING_COLS = {"SNP", "A1", "A2", "ID", "EA", "NEA", "RSID", "EFFECT_ALLELE",
               "OTHER_ALLELE", "SNPID", "CHR", "CHROM", "#CHROM", "DIRE", "POS"}


def read_pgc_vcf(raw_file: str) -> pl.DataFrame:
    """Stream a PGC VCF-style file, stripping ## comment lines."""
    if raw_file.endswith(".gz"):
        cat_cmd = f"zcat '{raw_file}'"
    else:
        cat_cmd = f"cat '{raw_file}'"
    cmd = f"{cat_cmd} | grep -v '^##' | sed 's/^#//'"
    proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE)
    df = pl.read_csv(
        proc.stdout,
        separator="\t",
        null_values=["NA", ".", "", "nan"],
        infer_schema_length=10000,
        schema_overrides={c: pl.String for c in STRING_COLS},
    )
    proc.wait()
    return df


def to_cojo(df: pl.DataFrame, col_map: dict, beta_is_or: bool,
            p_is_log: bool = False, n_override=None, n_scale=None) -> pl.DataFrame:
    """Rename columns and apply transformations to produce COJO format."""
    rename = {v: k for k, v in col_map.items() if v is not None}
    df = df.rename({old: new for old, new in rename.items() if old in df.columns})

    for col in ["freq", "beta", "se", "p", "n", "z"]:
        if col in df.columns and df[col].dtype != pl.Float64:
            df = df.with_columns(pl.col(col).cast(pl.Float64, strict=False))

    if beta_is_or:
        df = df.with_columns(
            pl.col("beta").map_elements(math.log, return_dtype=pl.Float64).alias("beta")
        )

    if p_is_log:
        df = df.with_columns((10 ** (-pl.col("p"))).alias("p"))

    if n_override is not None:
        df = df.with_columns(pl.lit(float(n_override)).alias("n"))

    # Scale N column (e.g. NEFFDIV2 * 2 = NEFF)
    if n_scale is not None and "n" in df.columns:
        df = df.with_columns((pl.col("n") * float(n_scale)).alias("n"))

    if "n" in df.columns:
        median_n = df["n"].drop_nulls().median()
        df = df.with_columns(pl.col("n").fill_null(median_n))
    else:
        print("  WARNING: No sample size column found.")
        df = df.with_columns(pl.lit(None).cast(pl.Float64).alias("n"))

    cojo_cols = ["snp", "a1", "a2", "freq", "beta", "se", "p", "n"]
    df = df.select([c for c in cojo_cols if c in df.columns])

    for col in ["a1", "a2"]:
        if col in df.columns and df[col].dtype == pl.String:
            df = df.with_columns(pl.col(col).str.to_uppercase())

    core = [c for c in ["snp", "a1", "a2", "freq", "beta", "se", "p"] if c in df.columns]
    df = df.drop_nulls(subset=core)

    return df.rename({"snp": "SNP", "a1": "A1", "a2": "A2",
                      "freq": "freq", "beta": "b", "se": "se", "p": "p", "n": "N"})


def process_standard(raw_file: str, col_map: dict, beta_is_or: bool,
                     sep="\t", **kwargs) -> pl.DataFrame:
    df = pl.read_csv(raw_file, separator=sep, null_values=["NA", ".", ""],
                     infer_schema_length=10000,
                     schema_overrides={c: pl.String for c in STRING_COLS})
    return to_cojo(df, col_map, beta_is_or, **kwargs)


def process_pgc_vcf(raw_file: str, col_map: dict, beta_is_or: bool,
                    **kwargs) -> pl.DataFrame:
    df = read_pgc_vcf(raw_file)
    return to_cojo(df, col_map, beta_is_or, **kwargs)


def process_pgc_vcf_zscore(raw_file: str, col_map: dict, beta_is_or: bool,
                           **kwargs) -> pl.DataFrame:
    """PGC VCF with Z-score only; derives SE and BETA."""
    df = read_pgc_vcf(raw_file)
    rename = {v: k for k, v in col_map.items() if v is not None}
    df = df.rename({old: new for old, new in rename.items() if old in df.columns})

    for col in ["freq", "z", "p", "n"]:
        if col in df.columns and df[col].dtype != pl.Float64:
            df = df.with_columns(pl.col(col).cast(pl.Float64, strict=False))

    n_override = kwargs.get("n_override", None)
    if n_override is not None:
        df = df.with_columns(pl.lit(float(n_override)).alias("n"))

    n_scale = kwargs.get("n_scale", None)
    if n_scale is not None and "n" in df.columns:
        df = df.with_columns((pl.col("n") * float(n_scale)).alias("n"))

    if "n" in df.columns:
        median_n = df["n"].drop_nulls().median()
        df = df.with_columns(pl.col("n").fill_null(median_n))

    df = df.with_columns(
        (1.0 / (pl.col("n") * 2.0 * pl.col("freq") * (1.0 - pl.col("freq"))).sqrt()).alias("se")
    )
    df = df.with_columns((pl.col("z") * pl.col("se")).alias("beta"))

    for col in ["a1", "a2"]:
        if col in df.columns and df[col].dtype == pl.String:
            df = df.with_columns(pl.col(col).str.to_uppercase())

    core = ["snp", "a1", "a2", "freq", "beta", "se", "p"]
    df = df.drop_nulls(subset=[c for c in core if c in df.columns])

    return df.select(["snp", "a1", "a2", "freq", "beta", "se", "p", "n"]).rename(
        {"snp": "SNP", "a1": "A1", "a2": "A2",
         "freq": "freq", "beta": "b", "se": "se", "p": "p", "n": "N"}
    )


FORMAT_HANDLERS = {
    "standard": process_standard,
    "pgc_vcf": process_pgc_vcf,
    "pgc_vcf_zscore": process_pgc_vcf_zscore,
}


def wrangle_source(source: dict, raw_dir: Path, out_dir: Path):
    sid = source["id"]
    raw_file = raw_dir / source["raw_file"]
    out_file = out_dir / source["output_file"]
    fmt = source.get("format", "standard")
    col_map = source["column_mapping"]
    beta_is_or = source.get("beta_is_or", False)
    p_is_log = source.get("p_is_log", False)
    n_override = source.get("n_override", None)
    n_scale = source.get("n_scale", None)

    if not raw_file.exists():
        print(f"  [SKIP] {sid}: raw file not found at {raw_file}")
        return False

    print(f"  [Processing] {sid} ({fmt})")
    handler = FORMAT_HANDLERS.get(fmt)
    if handler is None:
        print(f"  [ERROR] Unknown format: {fmt}")
        return False

    try:
        df = handler(str(raw_file), col_map, beta_is_or,
                     p_is_log=p_is_log, n_override=n_override, n_scale=n_scale)
        df.write_csv(str(out_file), separator="\t")
        print(f"  [Done] {len(df):,} variants -> {out_file}")
        return True
    except Exception as e:
        print(f"  [ERROR] {sid}: {e}")
        import traceback; traceback.print_exc()
        return False


def main():
    parser = argparse.ArgumentParser(description="Wrangle GWAS sumstats to COJO format.")
    parser.add_argument("--sources", type=Path, default=Path("sources.yaml"))
    parser.add_argument("--raw-dir", type=Path,
                        default=Path("../resources/raw_GWAS"))
    parser.add_argument("--out-dir", type=Path, default=Path("input"))
    parser.add_argument("--id", help="Process only this source ID")
    parser.add_argument("--list", action="store_true",
                        help="List sources and exit")
    args = parser.parse_args()

    sources = load_sources(args.sources)

    if args.list:
        print(f"{'ID':<25} {'Ancestry':<8} {'Exists':<6}  {'Raw file'}")
        print("-" * 75)
        for s in sources:
            raw = args.raw_dir / s["raw_file"]
            exists = "yes" if raw.exists() else "no"
            print(f"{s['id']:<25} {s.get('ancestry','?'):<8} {exists:<6}  {s['raw_file']}")
        return

    args.out_dir.mkdir(exist_ok=True)

    to_process = [s for s in sources if args.id is None or s["id"] == args.id]
    if not to_process:
        print(f"No sources matched id='{args.id}'")
        sys.exit(1)

    ok, skip = 0, 0
    for source in to_process:
        print(f"\n--- {source['id']} ---")
        if wrangle_source(source, args.raw_dir, args.out_dir):
            ok += 1
        else:
            skip += 1

    print(f"\nDone. {ok} processed, {skip} skipped.")


if __name__ == "__main__":
    main()
