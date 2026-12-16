"""
"Predicted Transcript Chromosomal Position" vs "Target Protein Chromosomal
Position" tile plots, one per cell type, for the ATLAS S-PrediXcan results.

Adapted from the single-cell elastic-net tile-plot script. The difference is
that it reads the per-cell-type annotated tables written by 03mapping.R
(mapping/annotated/sc_predixcan_results_annotated_<cell>.txt.gz) instead of
re-deriving coordinates and classes, so the plots agree with the results
tables:
  - gene and protein coordinates are both GRCh38 (biomaRt GRCh38 + Olink map)
  - cis = gene TSS within 1 Mb of the TSS of (any of) the protein's coding gene(s)
  - cis-same = the gene's Ensembl ID is one of the protein's coding-gene IDs
  - cis-different = another gene within the cis window; trans = everything else

Significance (--fdr-method):
  bh_celltypes  (default) the original script's rule: BH with the test count
                multiplied by --n-cell-types (default 6; conservative across cell types)
  qvalue        the per-cell-type Storey q-values from 03mapping.R, i.e. the same
                rows as mapping/fdr/sc_predixcan_results_fdr_<cell>.txt

Plot positions are gene / protein midpoints, as in the original script.
Proteins whose coding genes sit on different chromosomes (IL12A_IL12B) have no
single y position and are left out of the plot, as before.

Usage:
  python 04tile_plot.py --cell_type Keratin LSEC Periportal_Hepatocyte
  python 04tile_plot.py --cell_type all
  python 04tile_plot.py --cell_type Keratin --fdr-method qvalue
Outputs: plots/tile_<cell>.png and plots/tile_<cell>.tsv (the plotted rows);
         with --fdr-method qvalue the names end in _qvalue
"""

import argparse
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", message=".*numexpr.*")

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")  # no display on the server
import matplotlib.pyplot as plt


# CONFIG

REPO = Path(os.environ.get("REPO", Path.home() / "ATLAS" / "spredixcan"))
MAPPING_DIR = REPO / "mapping"
PLOT_DIR = REPO / "plots"
PROTEIN_MAP = Path("/home/claudia/ukbio/olink_protein_map_3k_v1.tsv")  # GRCh38 coordinates

CHROM_ORDER = [str(i) for i in range(1, 23)] + ["X"]  # add "Y" if you have it

# GRCh38 / hg38 primary assembly lengths (bp); matches the Olink map and the
# GRCh38 biomaRt coordinates used by 03mapping.R.
CHROM_LENGTHS = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
}

USECOLS = ["olink_id", "ensembl_id", "gene_name", "cds_name", "gene_chr", "gene_tss",
           "gene_stop", "zscore", "effect_size", "pvalue", "qvalue", "acting", "cis_category"]

COLORS = {
    "cis-same": "#2ca02c",       # green
    "cis-different": "#f2e600",  # yellow
    "trans": "#3b0f70",          # purple
}

# Filled dots overplot much more heavily than open circles, so the dense
# trans cloud gets a lower alpha than the two sparse cis classes.
ALPHAS = {"trans": 0.10, "cis-different": 0.45, "cis-same": 0.80}

# Drawn back to front, so the rarest class ends up on top.
DRAW_ORDER = ["trans", "cis-different", "cis-same"]


# HELPERS

def normalize_chrom(chrom_series: pd.Series) -> pd.Series:
    """Strip 'chr' prefixes, drop '.0' from numeric reads, make labels strings."""
    return (
        chrom_series.astype(str)
        .str.replace("chr", "", case=False, regex=False)
        .str.replace(r"\.0$", "", regex=True)
        .str.strip()
    )


def pretty_title(cell: str) -> str:
    """CUX2__Hepatic_Stellate_Cell -> 'Discovery for CUX2 Hepatic Stellate Cell Model'"""
    name = " ".join(p for p in cell.replace("__", "_").split("_") if p)
    if not name.lower().endswith("cell") and not name.lower().endswith("cells"):
        name += " Cell"
    return f"Discovery for {name} Model"


def bh_qvalues(pvals: np.ndarray, n_total: int) -> np.ndarray:
    """
    BH-adjusted q-values for a subset of p-values, given the total number of
    tests. Valid because the subset (p <= alpha) is a prefix of the globally
    sorted p-values, so within-subset ranks match global ranks.
    """
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n_total / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]  # step-up monotonicity
    q = np.clip(q, 0, 1)
    out = np.empty(len(p))
    out[order] = q
    return out


# LOADING

def load_significant(cell: str, method: str, alpha: float, n_cell_types: int) -> pd.DataFrame:
    """
    Stream the annotated table in chunks, keeping only candidate rows, so
    memory stays small even though each cell type has ~54 million tests.
    """
    path = MAPPING_DIR / "annotated" / f"sc_predixcan_results_annotated_{cell}.txt.gz"
    if not path.exists():
        raise FileNotFoundError(f"{path} not found -- run 03mapping.R for {cell} first")

    n_total = 0
    frames = []
    reader = pd.read_csv(path, sep="\t", usecols=USECOLS, chunksize=5_000_000,
                         dtype={"gene_chr": str}, keep_default_na=True, na_values=[""])
    for chunk in reader:
        n_total += int(chunk["pvalue"].notna().sum())
        if method == "qvalue":
            keep = chunk[chunk["qvalue"] < alpha]
        else:
            keep = chunk[chunk["pvalue"] <= alpha]  # superset of any BH rejection set
        if not keep.empty:
            frames.append(keep)
        print(f"  read {n_total:,} tests, {sum(len(f) for f in frames):,} candidates", flush=True)

    if not frames:
        raise ValueError(f"No candidate rows for {cell}")
    df = pd.concat(frames, ignore_index=True)

    if method == "bh_celltypes":
        n_corrected = n_total * n_cell_types
        df["fdr"] = bh_qvalues(df["pvalue"].to_numpy(), n_corrected)
        df = df[df["fdr"] < alpha].reset_index(drop=True)
        print(f"BH: {n_total:,} tests x {n_cell_types} cell types = {n_corrected:,}", flush=True)
    else:
        df["fdr"] = df["qvalue"]

    print(f"kept {len(df):,} at FDR < {alpha} ({method})", flush=True)
    return df


def load_protein_positions() -> pd.DataFrame:
    """One y position per protein (midpoint of its coding gene, GRCh38)."""
    pm = pd.read_csv(PROTEIN_MAP, sep="\t", dtype={"chr": str})
    pm = pm.rename(columns={"OlinkID": "olink_id", "chr": "protein_chr"})
    pm["protein_chr"] = normalize_chrom(pm["protein_chr"])

    # Heterodimers with subunits on different chromosomes (IL12A_IL12B, EBI3_IL27)
    # have no single y position; excluded rather than assigned arbitrarily.
    n_chr = pm.groupby("olink_id")["protein_chr"].nunique()
    ambiguous = n_chr[n_chr > 1].index
    pm = pm[~pm["olink_id"].isin(ambiguous)]
    # Remaining multi-gene proteins are same-chromosome paralogs (e.g. DEFA1/DEFA1B),
    # close enough that the choice does not move a point visibly.
    pm = pm.drop_duplicates(subset="olink_id", keep="first")
    pm["protein_pos"] = (pm["gene_start"] + pm["gene_end"]) / 2
    return pm[["olink_id", "protein_chr", "protein_pos"]], list(ambiguous)


# AXIS POSITIONS
#   axis_pos = chromosome_index + (position_within_chromosome / chrom_length)

def add_axis_position(df, chrom_col, pos_col, out_col, chrom_order=CHROM_ORDER):
    df = df.copy()
    df[chrom_col] = normalize_chrom(df[chrom_col])
    before = len(df)
    df = df[df[chrom_col].isin(chrom_order)]  # drop Y/MT/unplaced/missing
    if len(df) < before:
        print(f"  {chrom_col}: dropped {before - len(df):,} rows not on 1-22/X", flush=True)
    chrom_index = {c: i for i, c in enumerate(chrom_order)}
    rel_pos = (df[pos_col] / df[chrom_col].map(CHROM_LENGTHS)).clip(0, 1)
    df[out_col] = df[chrom_col].map(chrom_index) + rel_pos
    return df


# BUILD PLOT TABLE

def build_plot_data(sig: pd.DataFrame, prot_pos: pd.DataFrame, ambiguous: list) -> pd.DataFrame:
    df = sig.copy()

    n_amb = int(df["olink_id"].isin(ambiguous).sum())
    if n_amb:
        print(f"Dropping {n_amb:,} rows for heterodimeric proteins {ambiguous}", flush=True)
    df = df.merge(prot_pos, on="olink_id", how="inner")

    n_nocoord = int(df["gene_chr"].isna().sum())
    if n_nocoord:
        print(f"Dropping {n_nocoord:,} rows whose gene has no GRCh38 coordinates", flush=True)
    df = df[df["gene_chr"].notna()]

    df["pair_class"] = np.select(
        [df["cis_category"] == "same", df["cis_category"] == "different", df["acting"] == "trans"],
        ["cis-same", "cis-different", "trans"], default="unclassified")
    df = df[df["pair_class"] != "unclassified"]

    df["transcript_pos"] = (df["gene_tss"] + df["gene_stop"]) / 2
    df = add_axis_position(df, "gene_chr", "transcript_pos", "x_axis_pos")
    df = add_axis_position(df, "protein_chr", "protein_pos", "y_axis_pos")
    df["neg_log10_p"] = -np.log10(df["pvalue"].clip(lower=1e-300))

    counts = df["pair_class"].value_counts()
    print(f"Final: {len(df):,} associations", flush=True)
    for k in DRAW_ORDER:
        print(f"  {k}: {counts.get(k, 0):,}", flush=True)
    return df


# PLOT

def plot_tile(df, chrom_order=CHROM_ORDER, title="Discovery", size_by=None, dot_size=10):
    fig, ax = plt.subplots(figsize=(8, 8))

    for pair_class in DRAW_ORDER:
        sub = df[df["pair_class"] == pair_class]
        if sub.empty:
            continue
        sizes = dot_size if size_by is None else (sub[size_by].abs() * 3 + 4)
        ax.scatter(
            sub["x_axis_pos"], sub["y_axis_pos"],
            s=sizes,
            c=COLORS[pair_class],
            alpha=ALPHAS[pair_class],
            linewidths=0,
            label=f"{pair_class} (n={len(sub):,})",
            zorder=DRAW_ORDER.index(pair_class) + 1,
        )

    ax.grid(False)  # only the chromosome boundaries below, not a line at every tick
    n = len(chrom_order)
    for i in range(n + 1):
        ax.axvline(i, color="lightgray", lw=0.5, zorder=0)
        ax.axhline(i, color="lightgray", lw=0.5, zorder=0)

    ax.set_xlim(0, n)
    ax.set_ylim(0, n)
    ax.set_xticks(np.arange(n) + 0.5)
    ax.set_xticklabels(chrom_order, rotation=90, fontsize=8)
    ax.set_yticks(np.arange(n) + 0.5)
    ax.set_yticklabels(chrom_order, fontsize=8)
    ax.set_xlabel("Predicted Transcript Chromosomal Position")
    ax.set_ylabel("Target Protein Chromosomal Position")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_aspect("equal")
    leg = ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1),
                    fontsize=8, borderaxespad=0, markerscale=2.5)
    for handle in leg.legend_handles:
        handle.set_alpha(1.0)
    fig.tight_layout()
    return fig, ax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cell_type", nargs="+", required=True, help="cell types, or 'all'")
    ap.add_argument("--fdr-method", choices=["bh_celltypes", "qvalue"], default="bh_celltypes")
    ap.add_argument("--n-cell-types", type=int, default=6, help="for bh_celltypes (6 cell types analysed)")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--size-by", default=None, help="optional column for dot size, e.g. zscore")
    ap.add_argument("--out-dir", default=str(PLOT_DIR))
    args = ap.parse_args()

    cells = args.cell_type
    if cells == ["all"]:
        cells = sorted(p.name.replace("sc_predixcan_results_annotated_", "").replace(".txt.gz", "")
                       for p in (MAPPING_DIR / "annotated").glob("sc_predixcan_results_annotated_*.txt.gz"))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "" if args.fdr_method == "bh_celltypes" else "_qvalue"

    prot_pos, ambiguous = load_protein_positions()
    for cell in cells:
        print(f"===== {cell} =====", flush=True)
        sig = load_significant(cell, args.fdr_method, args.alpha, args.n_cell_types)
        plot_df = build_plot_data(sig, prot_pos, ambiguous)
        out_tsv = out_dir / f"tile_{cell}{suffix}.tsv"
        out_png = out_dir / f"tile_{cell}{suffix}.png"
        plot_df.to_csv(out_tsv, sep="\t", index=False)
        fig, _ = plot_tile(plot_df, title=pretty_title(cell), size_by=args.size_by)
        fig.savefig(out_png, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Wrote {out_png} and {out_tsv}", flush=True)


if __name__ == "__main__":
    main()
