#!/usr/bin/env python3
"""
rho_avg distribution for the l-ctPred PredictDb models.

Reads the `extra` table of each filtered .db in ~/ATLAS/l-ctpred/<CellType>/filtered_db/
and writes, into this script's directory:
  rho_avg_summary.csv      one row per cell type: n genes, median, mean, quartiles, ...
  rho_avg_by_gene.csv      every gene's rho_avg for every cell type (long format)
  rho_avg_density.png      3x3 small-multiple density plots, median labelled

Run with the scPrediXcan env:
  /home/aliya/anaconda3/envs/scPrediXcan/bin/python rho_avg_density.py
"""
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

LCTPRED = Path("/home/aliya/ATLAS/l-ctpred")
OUTDIR = Path(__file__).resolve().parent

# (cell type folder, lineage group) - panel order follows this list
CELL_TYPES = [
    ("Periportal_Hepatocyte", "Hepatocyte"),
    ("Keratin", "Cholangiocyte"),
    ("LSEC", "Endothelial"),
    ("CUX2__Hepatic_Stellate_Cell", "Mesenchymal"),
    ("Classical_Monocytes", "Myeloid"),
    ("pDC", "DC"),
    ("CD8_T_Cell", "T/NK"),
    ("B_Cell", "B"),
    ("Plasma_B_Cell", "Plasma B"),
]

# Colors (validated reference palette, light mode)
SERIES = "#2a78d6"
SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_2 = "#52514e"
GRID = "#e4e3df"


def pretty(name):
    return name.replace("__", "+ ").replace("_", " ")


def load(cell_type):
    db = next((LCTPRED / cell_type / "filtered_db").glob("*.db"))
    with sqlite3.connect(db) as con:
        df = pd.read_sql(
            "SELECT gene, genename, rho_avg, rho_se, cv_R2_avg, \"n.snps.in.model\" AS n_snps_in_model FROM extra",
            con,
        )
    return df.dropna(subset=["rho_avg"])


def main():
    frames, rows = [], []
    for ct, group in CELL_TYPES:
        df = load(ct)
        df.insert(0, "cell_type", ct)
        df.insert(1, "group", group)
        frames.append(df)
        r = df["rho_avg"]
        rows.append({
            "cell_type": ct, "group": group, "n_genes": len(r),
            "median_rho_avg": r.median(), "mean_rho_avg": r.mean(), "sd_rho_avg": r.std(),
            "q1_rho_avg": r.quantile(0.25), "q3_rho_avg": r.quantile(0.75),
            "min_rho_avg": r.min(), "max_rho_avg": r.max(),
            "pct_rho_gt_0.5": 100 * (r > 0.5).mean(),
        })

    allg = pd.concat(frames, ignore_index=True)
    summary = pd.DataFrame(rows)
    allg.to_csv(OUTDIR / "rho_avg_by_gene.csv", index=False)
    summary.round(4).to_csv(OUTDIR / "rho_avg_summary.csv", index=False)

    # ── 3x3 small multiples, shared axes ──────────────────────────────────
    # density drawn only over each model's observed range (filtered dbs drop rho < ~0.1)
    curves = {}
    for ct, _ in CELL_TYPES:
        r = allg.loc[allg.cell_type == ct, "rho_avg"]
        xs = np.linspace(r.min(), r.max(), 500)
        curves[ct] = (xs, gaussian_kde(r, bw_method=0.3)(xs))
    ymax = max(d.max() for _, d in curves.values()) * 1.15

    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": TEXT,
                         "axes.labelcolor": TEXT_2, "xtick.color": TEXT_2, "ytick.color": TEXT_2})
    fig, axes = plt.subplots(3, 3, figsize=(12, 9.5), sharex=True, sharey=True, facecolor=SURFACE)

    for ax, (ct, group), (_, s) in zip(axes.flat, CELL_TYPES, summary.iterrows()):
        ax.set_facecolor(SURFACE)
        xs, d = curves[ct]
        ax.fill_between(xs, d, color=SERIES, alpha=0.18, linewidth=0)
        ax.plot(xs, d, color=SERIES, linewidth=2)
        med = s["median_rho_avg"]
        ax.axvline(med, color=TEXT, linestyle="--", linewidth=1.2)
        ax.text(med - 0.02, ymax * 0.93, f"median = {med:.3f}", ha="right", va="top",
                fontsize=10, color=TEXT)
        ax.set_title(f"{pretty(ct)}", fontsize=12, color=TEXT, loc="left", fontweight="bold", pad=20)
        ax.text(0.0, 1.03, f"{group} · n = {int(s['n_genes']):,} genes", transform=ax.transAxes,
                fontsize=9, color=TEXT_2, va="bottom", ha="left")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, ymax)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)

    for ax in axes[-1]:
        ax.set_xlabel("rho_avg (cross-validated prediction correlation)", fontsize=10)
    for ax in axes[:, 0]:
        ax.set_ylabel("Density", fontsize=10)

    fig.suptitle("Distribution of rho_avg across l-ctPred models", fontsize=15,
                 color=TEXT, x=0.01, ha="left", fontweight="bold")
    fig.text(0.01, 0.945, "Genes in each filtered PredictDb database · dashed line = median",
             fontsize=10, color=TEXT_2, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93), h_pad=2.2)
    fig.savefig(OUTDIR / "rho_avg_density.png", dpi=200, facecolor=SURFACE)
    plt.close(fig)

    print(summary.round(3).to_string(index=False))
    print(f"\nWrote {OUTDIR/'rho_avg_summary.csv'}, {OUTDIR/'rho_avg_by_gene.csv'}, {OUTDIR/'rho_avg_density.png'}")


if __name__ == "__main__":
    main()
