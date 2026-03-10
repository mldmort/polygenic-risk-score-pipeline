#!/usr/bin/env python3
"""
PGS Evaluation — Conditional logistic regression with family strata.

Evaluates SCZ PGS performance across three methods:
  - SBayesRC Mode 1 (ancestry-matched sumstats + LD)
  - SBayesRC Mode 2 (primary sumstats + ancestry-specific LD)
  - PRS-CSx (multi-ancestry joint modeling)

Within each ancestry group:
  Null:  case_status ~ sex + PC1-10 | strata(FID)
  Full:  case_status ~ sex + PC1-10 + PGS | strata(FID)

Metrics: Nagelkerke R², delta-R², AUC, incremental AUC, with optional 95% CIs
         via cluster bootstrap (resampling FIDs).

Usage:
  python evaluate_pgs.py                        # no bootstrap (fast)
  python evaluate_pgs.py --n-boot 1000 --seed 42  # with bootstrap CIs
"""

import argparse
import warnings
from math import comb, log
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import roc_auc_score
from statsmodels.discrete.conditional_models import ConditionalLogit

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=UserWarning)

# =============================================================================
# CONFIG
# =============================================================================
BASE = Path("/expanse/projects/sebat1/miladm/UCSD/PGS_workflow")
MERGED_TSV = Path("/expanse/projects/sebat1/s3/data/sebat/pgs_results/all_cohorts_merged.tsv")
SCORE_DIR = BASE / "05_scoring" / "scores"
OUT_DIR = BASE / "06_evaluation" / "results"

# PGS assignment: ancestry -> (method_label, score_file_stem)
PGS_ASSIGNMENT = {
    "EUR": {
        "SBayesRC_Mode1": "sbayesrc_mode1/scz_eur",
        "SBayesRC_Mode2": "sbayesrc_mode2/scz_primary_eurLD",
        "PRSCSx":         "prscsx/scz_EUR",
        "PRSCSx_META":    "prscsx/scz_META",
        "PRSCSx_MVP":     "prscsx/scz_mvp_EUR",
        "PRSCSx_MVP_META": "prscsx/scz_mvp_META",
    },
    "AFR": {
        "SBayesRC_Mode1":     "sbayesrc_mode1/scz_afr",
        "SBayesRC_Mode1_MVP": "sbayesrc_mode1/scz_mvp_afr",
        "SBayesRC_Mode2":     "sbayesrc_mode2/scz_primary_afrLD",
        "PRSCSx":             "prscsx/scz_AFR",
        "PRSCSx_META":        "prscsx/scz_META",
        "PRSCSx_MVP":         "prscsx/scz_mvp_AFR",
        "PRSCSx_MVP_META":    "prscsx/scz_mvp_META",
    },
    "EAS": {
        "SBayesRC_Mode1": "sbayesrc_mode1/scz_eas",
        "SBayesRC_Mode2": "sbayesrc_mode2/scz_primary_easLD",
        "PRSCSx":         "prscsx/scz_EAS",
        "PRSCSx_META":    "prscsx/scz_META",
        "PRSCSx_MVP":     "prscsx/scz_mvp_EAS",
        "PRSCSx_MVP_META": "prscsx/scz_mvp_META",
    },
    "AMR": {
        "SBayesRC_Mode1": "sbayesrc_mode1/scz_amr",
        "SBayesRC_Mode2": "sbayesrc_mode2/scz_primary_eurLD",  # EUR LD fallback
        "PRSCSx":         "prscsx/scz_AMR",
        "PRSCSx_META":    "prscsx/scz_META",
        "PRSCSx_MVP":     "prscsx/scz_mvp_AMR",
        "PRSCSx_MVP_META": "prscsx/scz_mvp_META",
    },
}

PC_COLS = [f"joint_PC{i}" for i in range(1, 11)]
COVAR_COLS = ["sex"] + PC_COLS


# =============================================================================
# DATA LOADING
# =============================================================================
def load_phenotypes():
    """Load phenotype data from all_cohorts_merged.tsv, filter to SPARK."""
    print("[1] Loading phenotype data...")
    cols_needed = ["sample_id", "IID", "FID", "source", "case_status",
                   "final_ancestry", "sex"] + PC_COLS
    df = pd.read_csv(MERGED_TSV, sep="\t", usecols=cols_needed, dtype={"sex": str})

    n_total = len(df)
    df = df[df["source"].str.contains("spark", case=False, na=False)].copy()
    print(f"  SPARK samples: {len(df):,} / {n_total:,} total")

    df = df[df["case_status"].isin(["case", "control"])].copy()
    df["y"] = (df["case_status"] == "case").astype(int)

    df["sex"] = pd.to_numeric(df["sex"], errors="coerce")

    df = df.dropna(subset=["final_ancestry", "sex", "FID"] + PC_COLS)
    print(f"  After dropping missing covariates: {len(df):,}")

    print("  Ancestry breakdown:")
    for anc, grp in df.groupby("final_ancestry"):
        n_case = grp["y"].sum()
        n_ctrl = len(grp) - n_case
        n_fam = grp["FID"].nunique()
        print(f"    {anc}: {len(grp):,} samples ({n_case:,} cases, {n_ctrl:,} controls, {n_fam:,} families)")

    return df


def load_sscore(filepath):
    """Load a PLINK2 .sscore file, return IID -> score mapping."""
    df = pd.read_csv(filepath, sep="\t")
    return df[["#IID", "SCORE1_AVG"]].rename(columns={"#IID": "IID"})


def load_all_scores(pheno_df):
    """Load all .sscore files and merge with phenotype data."""
    print("\n[2] Loading PGS scores...")

    all_files = set()
    for anc_methods in PGS_ASSIGNMENT.values():
        for stem in anc_methods.values():
            all_files.add(stem)

    scores = {}
    for stem in sorted(all_files):
        fpath = SCORE_DIR / f"{stem}.sscore"
        if not fpath.exists():
            print(f"  [WARN] Missing: {fpath}")
            continue
        col_name = stem.replace("/", "_")
        sdf = load_sscore(fpath)
        sdf = sdf.rename(columns={"SCORE1_AVG": col_name})
        scores[col_name] = sdf
        print(f"  Loaded {stem}: {len(sdf):,} samples")

    merged = pheno_df.copy()
    for col_name, sdf in scores.items():
        merged = merged.merge(sdf, on="IID", how="left")

    print(f"  Merged dataset: {len(merged):,} samples, {merged.shape[1]} columns")
    return merged


# =============================================================================
# CONDITIONAL LOGISTIC REGRESSION
# =============================================================================
def strata_only_ll(y, groups):
    """
    Compute the strata-only (null) log-likelihood for conditional logistic regression.
    For group i with n_i members and k_i cases: LL_0_i = -log(C(n_i, k_i))
    """
    ll = 0.0
    for _, grp in y.groupby(groups):
        n_i = len(grp)
        k_i = int(grp.sum())
        if 0 < k_i < n_i:
            ll -= log(comb(n_i, k_i))
    return ll


def filter_informative_families(df):
    """Keep only families that have both cases and controls."""
    fam_stats = df.groupby("FID")["y"].agg(["sum", "count"])
    informative = fam_stats[(fam_stats["sum"] > 0) & (fam_stats["sum"] < fam_stats["count"])].index
    return df[df["FID"].isin(informative)].copy()


def nagelkerke_r2(ll_model, ll_null, n):
    """Compute Nagelkerke pseudo-R² given model and null log-likelihoods."""
    cox_snell = 1.0 - np.exp(2.0 * (ll_null - ll_model) / n)
    max_cox_snell = 1.0 - np.exp(2.0 * ll_null / n)
    if max_cox_snell == 0:
        return 0.0
    return cox_snell / max_cox_snell


def fit_conditional_logit(y, X, groups):
    """Fit conditional logistic regression. Returns result or None on failure."""
    try:
        model = ConditionalLogit(y, X, groups=groups)
        result = model.fit(disp=False, maxiter=200)
        return result
    except Exception:
        return None


def compute_auc(y, X, groups, result):
    """Compute AUC from conditional logit linear predictor."""
    try:
        linear_pred = X @ result.params
        return roc_auc_score(y, linear_pred)
    except Exception:
        return np.nan


def evaluate_single(df, pgs_col):
    """
    Run evaluation for a single ancestry-method combination.
    Returns dict with metrics or None if evaluation fails.
    """
    df_info = filter_informative_families(df)
    n_samples = len(df_info)
    n_families = df_info["FID"].nunique()
    n_cases = df_info["y"].sum()
    n_controls = n_samples - n_cases

    if n_samples < 50 or n_cases < 10 or n_controls < 10:
        return None

    df_eval = df_info.dropna(subset=[pgs_col]).copy()
    if len(df_eval) < n_samples * 0.5:
        return None

    y = df_eval["y"].values
    groups = df_eval["FID"].values

    pgs_vals = df_eval[pgs_col].values
    pgs_std = (pgs_vals - pgs_vals.mean()) / (pgs_vals.std() + 1e-10)

    X_covar = df_eval[COVAR_COLS].values.astype(float)
    X_full = np.column_stack([X_covar, pgs_std])

    ll_0 = strata_only_ll(pd.Series(y), pd.Series(groups))

    res_null = fit_conditional_logit(y, X_covar, groups)
    if res_null is None:
        return None

    res_full = fit_conditional_logit(y, X_full, groups)
    if res_full is None:
        return None

    n = len(y)
    r2_null = nagelkerke_r2(res_null.llf, ll_0, n)
    r2_full = nagelkerke_r2(res_full.llf, ll_0, n)
    delta_r2 = r2_full - r2_null

    auc_null = compute_auc(y, X_covar, groups, res_null)
    auc_full = compute_auc(y, X_full, groups, res_full)
    incr_auc = auc_full - auc_null

    pgs_beta = res_full.params[-1]
    pgs_pval = res_full.pvalues[-1]

    return {
        "n_samples": n,
        "n_families": n_families,
        "n_cases": int(n_cases),
        "n_controls": int(n_controls),
        "r2_null": r2_null,
        "r2_full": r2_full,
        "delta_r2": delta_r2,
        "auc_null": auc_null,
        "auc_full": auc_full,
        "incr_auc": incr_auc,
        "pgs_beta": pgs_beta,
        "pgs_pval": pgs_pval,
    }


# =============================================================================
# BOOTSTRAP
# =============================================================================
def bootstrap_delta_r2(df, pgs_col, n_boot=1000, seed=42):
    """
    Cluster bootstrap (resampling FIDs) for 95% CI on delta-R².
    Also bootstraps incremental AUC.
    """
    rng = np.random.RandomState(seed)

    df_info = filter_informative_families(df)
    df_eval = df_info.dropna(subset=[pgs_col]).copy()

    fids = df_eval["FID"].unique()
    n_fids = len(fids)

    boot_delta_r2 = []
    boot_incr_auc = []

    for b in range(n_boot):
        boot_fids = rng.choice(fids, size=n_fids, replace=True)

        boot_frames = []
        for i, fid in enumerate(boot_fids):
            fam_df = df_eval[df_eval["FID"] == fid].copy()
            fam_df["FID_boot"] = f"boot_{i}"
            boot_frames.append(fam_df)
        boot_df = pd.concat(boot_frames, ignore_index=True)

        fam_stats = boot_df.groupby("FID_boot")["y"].agg(["sum", "count"])
        informative = fam_stats[(fam_stats["sum"] > 0) & (fam_stats["sum"] < fam_stats["count"])].index
        boot_df = boot_df[boot_df["FID_boot"].isin(informative)]

        if len(boot_df) < 50:
            continue

        y = boot_df["y"].values
        groups = boot_df["FID_boot"].values

        pgs_vals = boot_df[pgs_col].values
        pgs_std = (pgs_vals - pgs_vals.mean()) / (pgs_vals.std() + 1e-10)

        X_covar = boot_df[COVAR_COLS].values.astype(float)
        X_full = np.column_stack([X_covar, pgs_std])

        ll_0 = strata_only_ll(pd.Series(y), pd.Series(groups))

        res_null = fit_conditional_logit(y, X_covar, groups)
        res_full = fit_conditional_logit(y, X_full, groups)

        if res_null is None or res_full is None:
            continue

        n = len(y)
        r2_n = nagelkerke_r2(res_null.llf, ll_0, n)
        r2_f = nagelkerke_r2(res_full.llf, ll_0, n)
        boot_delta_r2.append(r2_f - r2_n)

        try:
            auc_n = roc_auc_score(y, X_covar @ res_null.params)
            auc_f = roc_auc_score(y, X_full @ res_full.params)
            boot_incr_auc.append(auc_f - auc_n)
        except Exception:
            pass

    result = {}
    if len(boot_delta_r2) >= 20:
        arr = np.array(boot_delta_r2)
        result["delta_r2_ci_lo"] = np.percentile(arr, 2.5)
        result["delta_r2_ci_hi"] = np.percentile(arr, 97.5)
        result["n_boot_ok"] = len(boot_delta_r2)
    else:
        result["delta_r2_ci_lo"] = np.nan
        result["delta_r2_ci_hi"] = np.nan
        result["n_boot_ok"] = len(boot_delta_r2)

    if len(boot_incr_auc) >= 20:
        arr = np.array(boot_incr_auc)
        result["incr_auc_ci_lo"] = np.percentile(arr, 2.5)
        result["incr_auc_ci_hi"] = np.percentile(arr, 97.5)
    else:
        result["incr_auc_ci_lo"] = np.nan
        result["incr_auc_ci_hi"] = np.nan

    return result


# =============================================================================
# MAIN
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="PGS evaluation with conditional logistic regression.")
    parser.add_argument("--n-boot", type=int, default=0,
                        help="Bootstrap replicates for 95%% CIs (default: 0 = no bootstrap)")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    args = parser.parse_args()

    do_boot = args.n_boot > 0

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Load data
    pheno = load_phenotypes()
    merged = load_all_scores(pheno)

    merged_path = OUT_DIR / "merged_scores_phenotypes.tsv"
    merged.to_csv(merged_path, sep="\t", index=False)
    print(f"\n  Saved merged data: {merged_path}")

    # Evaluate
    boot_msg = f"bootstrap n={args.n_boot}" if do_boot else "no bootstrap"
    print(f"\n[3] Evaluating PGS ({boot_msg})...")
    results = []

    for ancestry in ["EUR", "AFR", "EAS", "AMR"]:
        anc_df = merged[merged["final_ancestry"] == ancestry].copy()
        if len(anc_df) == 0:
            print(f"\n  {ancestry}: No samples, skipping.")
            continue

        n_info = len(filter_informative_families(anc_df))
        print(f"\n  === {ancestry} ({len(anc_df):,} samples, {n_info:,} in informative families) ===")

        methods = PGS_ASSIGNMENT.get(ancestry, {})
        for method_label, score_stem in methods.items():
            pgs_col = score_stem.replace("/", "_")

            if pgs_col not in merged.columns:
                print(f"    {method_label}: score column '{pgs_col}' not found, skipping")
                continue

            print(f"    {method_label}...", end="", flush=True)

            # Point estimates
            point = evaluate_single(anc_df, pgs_col)
            if point is None:
                print(" FAILED (too few samples or convergence issue)")
                results.append({
                    "ancestry": ancestry,
                    "method": method_label,
                    "status": "failed",
                })
                continue

            # Bootstrap CIs (optional)
            if do_boot:
                boot = bootstrap_delta_r2(anc_df, pgs_col,
                                          n_boot=args.n_boot, seed=args.seed)
            else:
                boot = {
                    "delta_r2_ci_lo": np.nan,
                    "delta_r2_ci_hi": np.nan,
                    "incr_auc_ci_lo": np.nan,
                    "incr_auc_ci_hi": np.nan,
                    "n_boot_ok": 0,
                }

            row = {
                "ancestry": ancestry,
                "method": method_label,
                "status": "ok",
                **point,
                **boot,
            }
            results.append(row)

            if do_boot:
                print(f" delta-R²={point['delta_r2']:.5f} "
                      f"[{boot['delta_r2_ci_lo']:.5f}, {boot['delta_r2_ci_hi']:.5f}] "
                      f"| incr-AUC={point['incr_auc']:.4f} "
                      f"| PGS p={point['pgs_pval']:.2e}")
            else:
                print(f" delta-R²={point['delta_r2']:.5f} "
                      f"| incr-AUC={point['incr_auc']:.4f} "
                      f"| PGS p={point['pgs_pval']:.2e}")

    # Output results
    results_df = pd.DataFrame(results)
    suffix = "" if do_boot else "_noboot"
    out_path = OUT_DIR / f"evaluation_summary{suffix}.tsv"
    results_df.to_csv(out_path, sep="\t", index=False, float_format="%.6f")
    print(f"\n[4] Results saved: {out_path}")

    # Print summary table
    print("\n" + "=" * 100)
    print("SUMMARY: SCZ PGS Evaluation (conditional logistic regression, strata=FID)")
    print("=" * 100)
    ok = results_df[results_df["status"] == "ok"]
    if len(ok) > 0:
        if do_boot:
            print(f"\n{'Ancestry':<8} {'Method':<20} {'N':<8} {'Fam':<7} "
                  f"{'delta-R²':>10} {'95% CI':>22} "
                  f"{'incr-AUC':>10} {'95% CI':>22} "
                  f"{'PGS p':>10}")
            print("-" * 115)
            for _, r in ok.iterrows():
                ci_r2 = f"[{r['delta_r2_ci_lo']:.5f}, {r['delta_r2_ci_hi']:.5f}]"
                ci_auc = f"[{r['incr_auc_ci_lo']:.4f}, {r['incr_auc_ci_hi']:.4f}]"
                print(f"{r['ancestry']:<8} {r['method']:<20} {r['n_samples']:<8.0f} "
                      f"{r['n_families']:<7.0f} "
                      f"{r['delta_r2']:>10.5f} {ci_r2:>22} "
                      f"{r['incr_auc']:>10.4f} {ci_auc:>22} "
                      f"{r['pgs_pval']:>10.2e}")
        else:
            print(f"\n{'Ancestry':<8} {'Method':<20} {'N':<8} {'Fam':<7} "
                  f"{'delta-R²':>10} {'AUC_full':>10} {'incr-AUC':>10} "
                  f"{'PGS beta':>10} {'PGS p':>10}")
            print("-" * 100)
            for _, r in ok.iterrows():
                print(f"{r['ancestry']:<8} {r['method']:<20} {r['n_samples']:<8.0f} "
                      f"{r['n_families']:<7.0f} "
                      f"{r['delta_r2']:>10.5f} {r['auc_full']:>10.4f} "
                      f"{r['incr_auc']:>10.4f} "
                      f"{r['pgs_beta']:>10.5f} {r['pgs_pval']:>10.2e}")
    print("=" * 100)


if __name__ == "__main__":
    main()
