#!/usr/bin/env python3
"""
Plot PGS evaluation results — grouped bar plots of delta-R² and incremental AUC.
"""

import argparse
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description="Plot PGS evaluation results.")
    parser.add_argument("--input", required=True, help="Path to evaluation_summary TSV")
    parser.add_argument("--out-dir", required=True, help="Output directory for plots")
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t")
    df = df[df["status"] == "ok"].copy()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Ancestry display order and labels with sample counts
    ancestry_order = ["EUR", "AFR", "EAS", "AMR"]
    ancestry_labels = {}
    for anc in ancestry_order:
        row = df[df["ancestry"] == anc].iloc[0]
        n_case = int(row["n_cases"])
        n_ctrl = int(row["n_controls"])
        ancestry_labels[anc] = f"{anc}\n({n_case:,} cases / {n_ctrl:,} controls)"

    # Define 4 display methods with per-ancestry source mapping
    # For SBayesRC Mode1: use MVP AFR for AFR, original for others
    display_methods = [
        {
            "label": "SBayesRC M1",
            "color": "#4C72B0",
            "source": {"EUR": "SBayesRC_Mode1", "AFR": "SBayesRC_Mode1_MVP",
                        "EAS": "SBayesRC_Mode1", "AMR": "SBayesRC_Mode1"},
        },
        {
            "label": "SBayesRC M2",
            "color": "#55A868",
            "source": {"EUR": "SBayesRC_Mode2", "AFR": "SBayesRC_Mode2",
                        "EAS": "SBayesRC_Mode2", "AMR": "SBayesRC_Mode2"},
        },
        {
            "label": "PRS-CSx",
            "color": "#C44E52",
            "source": {"EUR": "PRSCSx_MVP", "AFR": "PRSCSx_MVP",
                        "EAS": "PRSCSx_MVP", "AMR": "PRSCSx_MVP"},
        },
        {
            "label": "PRS-CSx META",
            "color": "#8172B2",
            "source": {"EUR": "PRSCSx_MVP_META", "AFR": "PRSCSx_MVP_META",
                        "EAS": "PRSCSx_MVP_META", "AMR": "PRSCSx_MVP_META"},
        },
    ]
    n_methods = len(display_methods)

    # Significance markers
    def sig_marker(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        return ""

    # ---- Plot function ----
    def make_barplot(metric, ylabel, title, filename):
        group_width = 0.70
        bar_width = group_width / n_methods
        fig, ax = plt.subplots(figsize=(12, 6))

        x = np.arange(len(ancestry_order))
        offsets = np.arange(n_methods) - (n_methods - 1) / 2

        for i, meth in enumerate(display_methods):
            vals = []
            sigs = []
            for anc in ancestry_order:
                src = meth["source"][anc]
                row = df[(df["ancestry"] == anc) & (df["method"] == src)]
                if len(row) == 0:
                    vals.append(0)
                    sigs.append("")
                else:
                    vals.append(row[metric].values[0])
                    sigs.append(sig_marker(row["pgs_pval"].values[0]))
            positions = x + offsets[i] * bar_width
            ax.bar(
                positions, vals, bar_width * 0.85,
                label=meth["label"],
                color=meth["color"], edgecolor="white", linewidth=0.5
            )
            for pos, val, sig in zip(positions, vals, sigs):
                if sig:
                    ax.text(pos, val + abs(val) * 0.05 + 0.0001, sig,
                            ha="center", va="bottom", fontsize=10, fontweight="bold")

        ax.set_xticks(x)
        ax.set_xticklabels([ancestry_labels[a] for a in ancestry_order], fontsize=11)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(title, fontsize=14, fontweight="bold")
        ax.axhline(0, color="black", linewidth=0.5, linestyle="-")
        ax.legend(fontsize=9, loc="upper right", framealpha=0.9)
        ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.4f"))

        ax.text(0.01, 0.97, "* p<0.05  ** p<0.01  *** p<0.001",
                transform=ax.transAxes, fontsize=8, va="top", color="gray")
        ax.text(0.01, 0.93, "SBayesRC M1 uses MVP AFR for AFR ancestry; PRS-CSx uses MVP AFR for all",
                transform=ax.transAxes, fontsize=7, va="top", color="gray", style="italic")

        fig.tight_layout()
        fig.savefig(out_dir / filename, dpi=150, bbox_inches="tight")
        print(f"Saved: {out_dir / filename}")
        plt.close(fig)

    # ---- Generate plots ----
    make_barplot(
        "delta_r2",
        "Nagelkerke \u0394R\u00b2",
        "PGS Predictive Performance: Nagelkerke \u0394R\u00b2\n(conditional logistic regression, SPARK families)",
        "delta_r2_barplot.png"
    )

    make_barplot(
        "incr_auc",
        "Incremental AUC",
        "PGS Predictive Performance: Incremental AUC\n(conditional logistic regression, SPARK families)",
        "incr_auc_barplot.png"
    )

    # ---- Summary table ----
    print("\n=== Summary ===")
    print(f"{'Ancestry':<8} {'Cases':>8} {'Controls':>8} {'Families':>8} {'Best Method':<28} {'\u0394R\u00b2':>10} {'p-value':>12}")
    print("-" * 90)
    for anc in ancestry_order:
        sub = df[df["ancestry"] == anc]
        best = sub.loc[sub["delta_r2"].idxmax()]
        print(f"{anc:<8} {int(best['n_cases']):>8,} {int(best['n_controls']):>8,} "
              f"{int(best['n_families']):>8,} {best['method']:<28} {best['delta_r2']:>10.6f} "
              f"{best['pgs_pval']:>12.2e}")


if __name__ == "__main__":
    main()
