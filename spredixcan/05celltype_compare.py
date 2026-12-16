"""
Compare S-PrediXcan results ACROSS cell types: what is shared, what is specific,
and where z-scores differ more than chance allows.

Reads mapping/annotated/sc_predixcan_results_annotated_<cell>.txt.gz (from
03mapping.R) and the model .db files. Writes to compare/.

Significance per cell type (same rule as 04tile_plot.py's default):
  BH FDR < --alpha with the test count multiplied by --n-cell-types (9).

1. Strict specificity
   specific to A  = significant in A, and p > --null-p (0.05) in every other cell type
   shared (all)   = significant in every cell type
   partial        = everything else (significant in some, borderline in others)

2. Difference test for each significant pair and each pair of cell types
   d = (z_A - z_B) / sqrt(2 - 2*rho_g)
   rho_g is the null correlation between the two cell types' z-scores for gene g,
   estimated empirically from that gene's z-scores across all ~2,900 proteins
   (dropping proteins with p < 1e-4 in either cell type). It captures how similar
   the two models are, including LD, without needing a reference panel. rho is
   capped at 0.99 so near-identical models can't produce huge statistics from tiny
   differences. p-values are BH-adjusted across all tests in the table.
   Calibration check (Keratin vs LSEC, pairs with p >= 1e-4 in both): SD of d = 0.99,
   5.0% with |d| > 1.96, so the test is well calibrated. But strong signals make it
   very powerful (a 10% difference in z is "significant" when z ~ 30), so each test
   is also classified by size:
     opposite   diff FDR < alpha, |z| > 1.96 in both, opposite signs
     magnitude  diff FDR < alpha, |z| at least --min-ratio (2) times larger in one cell type
     small      diff FDR < alpha but neither of the above (statistically, not practically, different)
     similar    diff FDR >= alpha
   Caveat found on the first run: "opposite" and "magnitude" pairs are concentrated in
   genes whose two models disagree (median null z correlation -0.34 for "opposite"),
   so they mostly reflect different models, not different biology. diff_tests.tsv
   therefore carries weight_corr / null_z_corr, and the summary also counts only
   genes whose models agree (null z correlation >= --agree-rho, default 0.5).

3. Figures
   upset.png                  overlap of significant pairs across cell types
   specific_tile.png          tile plot of strictly cell-type-specific pairs, colored by cell type
   zscatter_<A>_vs_<B>.png    z vs z for significant pairs, colored by difference type
   hotspot_heatmap.png        trans hotspots: number of proteins hit per locus and cell type

Tables
   pairs_by_celltype.tsv      one row per pair significant anywhere: z, p, sig per cell type, class
   diff_tests.tsv             difference tests (pair x cell-type pair)
   gene_similarity.tsv        per gene: model-weight correlation and null z correlation per cell-type pair
   hotspots.tsv               the heatmap's numbers
   summary.txt                headline counts

Usage:
  python 05celltype_compare.py                     # every cell type that has been mapped
  python 05celltype_compare.py --cell_type Keratin LSEC Periportal_Hepatocyte
"""

import argparse
import importlib.util
import itertools
import os
import sqlite3
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", message=".*numexpr.*")

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

REPO = Path(os.environ.get("REPO", Path.home() / "ATLAS" / "spredixcan"))
MODEL_DIR = Path(os.environ.get("MODEL_DIR", Path.home() / "ATLAS" / "l-ctpred"))
ANN_DIR = REPO / "mapping" / "annotated"

# reuse the tile-plot helpers (file name starts with a digit, so load by path)
_spec = importlib.util.spec_from_file_location("tile", REPO / "04tile_plot.py")
tile = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tile)

COLS = ["olink_id", "ensembl_id", "gene_name", "cds_name", "gene_chr", "gene_tss",
        "gene_stop", "zscore", "pvalue", "acting", "cis_category"]
CELL_COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd",
               "#8c564b", "#e377c2", "#17becf", "#bcbd22"]


def log(*a):
    print(*a, flush=True)


def short(cell):
    return cell.replace("__", "_")


# ------------------------------------------------------------------ loading

def bh(p, n_total):
    """BH q-values for p (a prefix of the sorted p-values), given the total test count."""
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * n_total / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1].clip(0, 1)
    out = np.empty(len(p))
    out[o] = q
    return out


def load_cell(cell, alpha, n_cell_types):
    """
    Returns
      full: compact table of every test (key, gene code, z, p), sorted by key
      sig:  annotated rows significant in this cell type
    """
    path = ANN_DIR / f"sc_predixcan_results_annotated_{cell}.txt.gz"
    log(f"reading {path.name}")
    t = pacsv.read_csv(
        path,
        parse_options=pacsv.ParseOptions(delimiter="\t"),
        convert_options=pacsv.ConvertOptions(
            include_columns=COLS,
            column_types={"gene_chr": pa.string(), "gene_tss": pa.float64(), "gene_stop": pa.float64()},
            null_values=["", "NA"], strings_can_be_null=True),
    )
    o = pc.cast(pc.utf8_slice_codeunits(t["olink_id"], 3), pa.int64()).to_numpy()
    g = pc.cast(pc.utf8_slice_codeunits(t["ensembl_id"], 4), pa.int64()).to_numpy()
    key = o * 1_000_000 + g
    z = t["zscore"].to_numpy(zero_copy_only=False).astype(np.float32)
    p = t["pvalue"].to_numpy(zero_copy_only=False).astype(np.float64)

    ok = ~np.isnan(p)
    n_total = int(ok.sum())
    cand = np.where(ok & (p <= alpha))[0]
    q = bh(p[cand], n_total * n_cell_types)
    sig_idx = cand[q < alpha]
    sig = t.take(pa.array(sig_idx)).to_pandas()
    sig["key"] = key[sig_idx]
    log(f"  {n_total:,} tests; {len(sig_idx):,} significant (BH x {n_cell_types} cell types)")

    order = np.argsort(key, kind="stable")
    full = {"key": key[order], "g": g[order], "z": z[order], "p": p[order]}
    del t
    return full, sig


def lookup(full, keys):
    """z and p for keys (NaN where the pair wasn't tested in this cell type)."""
    i = np.searchsorted(full["key"], keys)
    i = np.clip(i, 0, len(full["key"]) - 1)
    hit = full["key"][i] == keys
    z = np.where(hit, full["z"][i], np.nan)
    p = np.where(hit, full["p"][i], np.nan)
    return z, p


# ------------------------------------------------------------------ gene similarity

def null_corr(fa, fb, exclude_p=1e-4):
    """Per-gene correlation of z across proteins between two cell types (null-ish rows only)."""
    i = np.searchsorted(fb["key"], fa["key"])
    i = np.clip(i, 0, len(fb["key"]) - 1)
    hit = fb["key"][i] == fa["key"]
    ia = np.where(hit)[0]
    ib = i[hit]
    za, zb = fa["z"][ia].astype(float), fb["z"][ib].astype(float)
    keep = (fa["p"][ia] >= exclude_p) & (fb["p"][ib] >= exclude_p) & ~np.isnan(za) & ~np.isnan(zb)
    g = fa["g"][ia][keep]
    za, zb = za[keep], zb[keep]
    genes, inv = np.unique(g, return_inverse=True)
    n = np.bincount(inv)
    sx, sy = np.bincount(inv, za), np.bincount(inv, zb)
    sxx, syy, sxy = np.bincount(inv, za * za), np.bincount(inv, zb * zb), np.bincount(inv, za * zb)
    cov = sxy / n - (sx / n) * (sy / n)
    vx = sxx / n - (sx / n) ** 2
    vy = syy / n - (sy / n) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        r = cov / np.sqrt(vx * vy)
    r[n < 100] = np.nan
    return pd.Series(r, index=genes)


def weight_corr(cells):
    """Per-gene correlation of model SNP weights (missing SNP = weight 0) between cell types."""
    W = {}
    for c in cells:
        db = MODEL_DIR / c / "filtered_db" / "predict_db_Model_training_filtered.db"
        con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        w = pd.read_sql("select gene, rsid, weight from weights", con)
        con.close()
        w["g"] = w["gene"].str.slice(4).str.split(".").str[0].astype(np.int64)
        W[c] = w[["g", "rsid", "weight"]]
    out = {}
    for a, b in itertools.combinations(cells, 2):
        m = W[a].merge(W[b], on=["g", "rsid"], how="outer", suffixes=("_a", "_b"))
        both = set(W[a]["g"]) & set(W[b]["g"])
        m = m[m["g"].isin(both)].fillna(0.0)
        gb = m.groupby("g")
        sa, sb = gb["weight_a"].std(ddof=0), gb["weight_b"].std(ddof=0)
        cov = gb.apply(lambda d: ((d.weight_a - d.weight_a.mean()) * (d.weight_b - d.weight_b.mean())).mean())
        out[(a, b)] = (cov / (sa * sb)).replace([np.inf, -np.inf], np.nan)
    return out


# ------------------------------------------------------------------ figures

def upset(sigsets, cells, path, top=30):
    allk = np.unique(np.concatenate([s for s in sigsets.values()]))
    member = np.column_stack([np.isin(allk, sigsets[c]) for c in cells])
    combos, counts = np.unique(member, axis=0, return_counts=True)
    order = np.argsort(-counts)[:top]
    combos, counts = combos[order], counts[order]

    n = len(cells)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(max(6, 0.45 * len(counts) + 3), 3 + 0.45 * n),
                                   gridspec_kw={"height_ratios": [3, 0.35 * n + 0.5]}, sharex=True)
    x = np.arange(len(counts))
    ax1.bar(x, counts, color="#444")
    for xi, c in zip(x, counts):
        ax1.text(xi, c, f"{c:,}", ha="center", va="bottom", fontsize=7, rotation=90)
    ax1.set_ylabel("Significant gene-protein pairs")
    ax1.set_title("Overlap of significant pairs across cell types", loc="left", fontweight="bold")
    ax1.spines[["top", "right"]].set_visible(False)
    ax1.set_ylim(0, counts.max() * 1.18)
    for j in range(n):
        ax2.scatter(x, np.full(len(x), j), color="#ddd", s=40, zorder=1)
    for xi, row in zip(x, combos):
        ys = np.where(row)[0]
        ax2.scatter(np.full(len(ys), xi), ys, color="#222", s=40, zorder=2)
        if len(ys) > 1:
            ax2.plot([xi, xi], [ys.min(), ys.max()], color="#222", lw=1.5, zorder=2)
    ax2.set_yticks(range(n))
    ax2.set_yticklabels([short(c) for c in cells], fontsize=8)
    ax2.set_xticks([])
    ax2.set_ylim(-0.6, n - 0.4)
    for s in ax2.spines.values():
        s.set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def specific_tile(spec_df, cells, path):
    prot_pos, ambiguous = tile.load_protein_positions()
    df = spec_df[~spec_df["olink_id"].isin(ambiguous)].merge(prot_pos, on="olink_id", how="inner")
    df = df[df["gene_chr"].notna()].copy()
    df["transcript_pos"] = (df["gene_tss"] + df["gene_stop"]) / 2
    df = tile.add_axis_position(df, "gene_chr", "transcript_pos", "x_axis_pos")
    df = tile.add_axis_position(df, "protein_chr", "protein_pos", "y_axis_pos")

    fig, ax = plt.subplots(figsize=(8, 8))
    # biggest group first so smaller groups stay visible on top
    order = df["specific_to"].value_counts().index.tolist()
    for z, c in enumerate(order):
        sub = df[df["specific_to"] == c]
        ax.scatter(sub["x_axis_pos"], sub["y_axis_pos"], s=8, linewidths=0, alpha=0.6,
                   c=CELL_COLORS[cells.index(c) % len(CELL_COLORS)],
                   label=f"{short(c)} only (n={len(sub):,})", zorder=z + 1)
    n = len(tile.CHROM_ORDER)
    ax.grid(False)
    for i in range(n + 1):
        ax.axvline(i, color="lightgray", lw=0.5, zorder=0)
        ax.axhline(i, color="lightgray", lw=0.5, zorder=0)
    ax.set_xlim(0, n); ax.set_ylim(0, n)
    ax.set_xticks(np.arange(n) + 0.5); ax.set_xticklabels(tile.CHROM_ORDER, rotation=90, fontsize=8)
    ax.set_yticks(np.arange(n) + 0.5); ax.set_yticklabels(tile.CHROM_ORDER, fontsize=8)
    ax.set_xlabel("Predicted Transcript Chromosomal Position")
    ax.set_ylabel("Target Protein Chromosomal Position")
    ax.set_title("Cell-type-specific associations", loc="left", fontweight="bold")
    ax.set_aspect("equal")
    leg = ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1), fontsize=8, markerscale=2.5)
    for h in leg.legend_handles:
        h.set_alpha(1.0)
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def zscatter(d, a, b, min_ratio, path):
    sub = d.dropna(subset=["z_a", "z_b"])
    lim = np.nanpercentile(np.abs(np.r_[sub["z_a"], sub["z_b"]]), 99.9) * 1.05
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    styles = [("similar", "#bbbbbb", "not different"),
              ("small", "#777777", f"different, < {min_ratio:g}x"),
              ("magnitude", "#d62728", f"different, >= {min_ratio:g}x"),
              ("opposite", "#1f77b4", "opposite direction")]
    for k, col, lab in styles:
        s_ = sub[sub["diff_type"] == k]
        ax.scatter(s_["z_a"], s_["z_b"], s=3 if k in ("similar", "small") else 6, c=col,
                   alpha=0.3 if k in ("similar", "small") else 0.7, linewidths=0,
                   label=f"{lab} (n={len(s_):,})", rasterized=True)
    ax.plot([-lim, lim], [-lim, lim], color="black", lw=0.6)
    ax.axhline(0, color="lightgray", lw=0.5); ax.axvline(0, color="lightgray", lw=0.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel(f"z-score, {short(a)}"); ax.set_ylabel(f"z-score, {short(b)}")
    r = np.corrcoef(sub["z_a"], sub["z_b"])[0, 1]
    ax.set_title(f"{short(a)} vs {short(b)}  (r = {r:.2f})", loc="left", fontweight="bold")
    leg = ax.legend(frameon=False, loc="upper left", fontsize=8, markerscale=3)
    for h in leg.legend_handles:
        h.set_alpha(1.0)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def hotspots(sig_all, cells, out_tsv, path, top=25, gap=250_000, max_span=3_000_000):
    """Group trans-associated genes into loci (TSS within `gap` of the previous gene, locus at most
    `max_span` wide, so dense regions don't chain into 20 Mb blocks) and count proteins hit."""
    tr = sig_all[(sig_all["acting"] == "trans") & sig_all["gene_chr"].notna()].copy()
    genes = tr[["ensembl_id", "gene_name", "gene_chr", "gene_tss"]].drop_duplicates("ensembl_id")
    chrom_rank = {c: i for i, c in enumerate(tile.CHROM_ORDER + ["Y", "MT"])}
    genes["cr"] = genes["gene_chr"].map(chrom_rank)
    genes = genes.sort_values(["cr", "gene_tss"])
    loci, cur, start, prev_chr, prev_tss = [], 0, None, None, None
    for chrom, tss in zip(genes["gene_chr"], genes["gene_tss"]):
        if chrom != prev_chr or tss - prev_tss > gap or tss - start > max_span:
            cur += 1
            start = tss
        loci.append(cur)
        prev_chr, prev_tss = chrom, tss
    genes["locus"] = loci
    tr = tr.merge(genes[["ensembl_id", "locus"]], on="ensembl_id")

    counts = tr.groupby(["locus", "cell_type"])["olink_id"].nunique().unstack(fill_value=0)
    counts = counts.reindex(columns=cells, fill_value=0)
    counts = counts.loc[counts.max(axis=1).sort_values(ascending=False).index[:top]]

    def label(loc):
        gl = genes[genes["locus"] == loc]
        hub = tr[tr["locus"] == loc].groupby("gene_name")["olink_id"].nunique().idxmax()
        lo, hi = gl["gene_tss"].min() / 1e6, gl["gene_tss"].max() / 1e6
        return f"chr{gl['gene_chr'].iloc[0]}:{lo:.1f}-{hi:.1f} Mb ({hub})"

    counts.index = [label(l) for l in counts.index]
    counts.to_csv(out_tsv, sep="\t")

    fig, ax = plt.subplots(figsize=(1.1 * len(cells) + 4, 0.32 * len(counts) + 1.5))
    im = ax.imshow(counts.values, aspect="auto", cmap="viridis", norm=LogNorm(vmin=1, vmax=max(2, counts.values.max())))
    for i in range(counts.shape[0]):
        for j in range(counts.shape[1]):
            v = counts.values[i, j]
            ax.text(j, i, f"{v:,}", ha="center", va="center", fontsize=7,
                    color="white" if v < counts.values.max() ** 0.6 else "black")
    ax.set_xticks(range(len(cells))); ax.set_xticklabels([short(c) for c in cells], rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(len(counts))); ax.set_yticklabels(counts.index, fontsize=7)
    ax.set_title("Trans hotspots: proteins associated per locus", loc="left", fontweight="bold")
    fig.colorbar(im, ax=ax, shrink=0.6, label="proteins (log scale)")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cell_type", nargs="+", default=["all"])
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--n-cell-types", type=int, default=6)
    ap.add_argument("--null-p", type=float, default=0.05, help="'clearly null elsewhere' threshold")
    ap.add_argument("--min-ratio", type=float, default=2.0, help="|z| ratio for a 'magnitude' difference")
    ap.add_argument("--agree-rho", type=float, default=0.5, help="null z correlation above which two models 'agree'")
    ap.add_argument("--out-dir", default=str(REPO / "compare"))
    args = ap.parse_args()

    cells = args.cell_type
    if cells == ["all"]:
        cells = sorted(p.name[len("sc_predixcan_results_annotated_"):-len(".txt.gz")]
                       for p in ANN_DIR.glob("sc_predixcan_results_annotated_*.txt.gz"))
    if len(cells) < 2:
        raise SystemExit("need at least two mapped cell types")
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)
    log("cell types:", ", ".join(cells))

    full, sigs = {}, {}
    for c in cells:
        full[c], sigs[c] = load_cell(c, args.alpha, args.n_cell_types)

    sig_all = pd.concat([s.assign(cell_type=c) for c, s in sigs.items()], ignore_index=True)
    sigsets = {c: np.unique(s["key"].to_numpy()) for c, s in sigs.items()}

    # ---- wide table over every pair significant anywhere
    annot = (sig_all.sort_values("pvalue")
             .drop_duplicates("key")[["key", "olink_id", "ensembl_id", "gene_name", "cds_name",
                                      "gene_chr", "gene_tss", "gene_stop", "acting", "cis_category"]])
    wide = annot.sort_values("key").reset_index(drop=True)
    keys = wide["key"].to_numpy()
    for c in cells:
        z, p = lookup(full[c], keys)
        wide[f"z_{c}"], wide[f"p_{c}"] = z, p
        wide[f"sig_{c}"] = np.isin(keys, sigsets[c])
    sigm = wide[[f"sig_{c}" for c in cells]].to_numpy()
    pm = wide[[f"p_{c}" for c in cells]].to_numpy()
    wide["n_sig"] = sigm.sum(axis=1)
    spec = np.full(len(wide), "", dtype=object)
    for j, c in enumerate(cells):
        others = [k for k in range(len(cells)) if k != j]
        null_elsewhere = np.all(pm[:, others] > args.null_p, axis=1)  # NaN (untested) counts as not null
        spec[(sigm[:, j]) & (sigm.sum(axis=1) == 1) & null_elsewhere] = c
    wide["specific_to"] = spec
    wide["class"] = np.where(wide["n_sig"] == len(cells), "shared_all",
                    np.where(wide["specific_to"] != "", "specific", "partial"))
    wide.drop(columns="key").to_csv(out / "pairs_by_celltype.tsv", sep="\t", index=False)
    log(f"pairs significant anywhere: {len(wide):,}")

    # ---- gene similarity
    log("model weight correlations ...")
    wcor = weight_corr(cells)
    log("null z correlations ...")
    gsim = []
    rho = {}
    for a, b in itertools.combinations(cells, 2):
        rho[(a, b)] = null_corr(full[a], full[b])
        gsim.append(pd.DataFrame({"g": rho[(a, b)].index, "cell_a": a, "cell_b": b,
                                  "null_z_corr": rho[(a, b)].values})
                    .merge(wcor[(a, b)].rename("weight_corr").rename_axis("g").reset_index(), on="g", how="left"))
    gsim = pd.concat(gsim, ignore_index=True)
    gsim.insert(0, "ensembl_id", "ENSG" + gsim.pop("g").astype(str).str.zfill(11))
    gsim.to_csv(out / "gene_similarity.tsv", sep="\t", index=False)

    # ---- difference tests
    log("difference tests ...")
    gcode = (keys % 1_000_000)
    diffs = []
    for a, b in itertools.combinations(cells, 2):
        mask = (wide[f"sig_{a}"] | wide[f"sig_{b}"]).to_numpy()
        d = wide.loc[mask, ["olink_id", "ensembl_id", "gene_name", "cds_name", "acting", "cis_category"]].copy()
        d["cell_a"], d["cell_b"] = a, b
        d["z_a"], d["z_b"] = wide.loc[mask, f"z_{a}"].to_numpy(), wide.loc[mask, f"z_{b}"].to_numpy()
        r = rho[(a, b)].reindex(gcode[mask]).to_numpy()
        d["rho"] = r
        rr = np.clip(r, -0.99, 0.99)
        d["diff_z"] = (d["z_a"] - d["z_b"]) / np.sqrt(2 - 2 * rr)
        diffs.append(d)
    diffs = pd.concat(diffs, ignore_index=True)
    ok = diffs["diff_z"].notna().to_numpy()
    diffs["diff_p"] = np.nan
    diffs.loc[ok, "diff_p"] = 2 * stats.norm.sf(np.abs(diffs.loc[ok, "diff_z"]))
    diffs["diff_fdr"] = np.nan
    pv = diffs.loc[ok, "diff_p"].to_numpy()
    diffs.loc[ok, "diff_fdr"] = bh(pv, len(pv))
    aza, azb = diffs["z_a"].abs(), diffs["z_b"].abs()
    diffs["z_ratio"] = np.maximum(aza, azb) / np.minimum(aza, azb).clip(lower=1e-3)
    dsig = diffs["diff_fdr"] < args.alpha
    opposite = dsig & (aza > 1.96) & (azb > 1.96) & (np.sign(diffs["z_a"]) != np.sign(diffs["z_b"]))
    magnitude = dsig & ~opposite & (diffs["z_ratio"] >= args.min_ratio)
    diffs["diff_type"] = np.select([opposite, magnitude, dsig], ["opposite", "magnitude", "small"], "similar")
    diffs.loc[~ok, "diff_type"] = "untested"
    diffs = diffs.merge(gsim, on=["ensembl_id", "cell_a", "cell_b"], how="left")
    diffs["models_agree"] = diffs["null_z_corr"] >= args.agree_rho
    diffs.to_csv(out / "diff_tests.tsv", sep="\t", index=False)

    # ---- figures
    log("figures ...")
    upset(sigsets, cells, out / "upset.png")
    sp = wide[wide["class"] == "specific"]
    if len(sp):
        specific_tile(sp, cells, out / "specific_tile.png")
    for (a, b), d in diffs.groupby(["cell_a", "cell_b"], sort=False):
        zscatter(d, a, b, args.min_ratio, out / f"zscatter_{short(a)}_vs_{short(b)}.png")
    hotspots(sig_all, cells, out / "hotspots.tsv", out / "hotspot_heatmap.png")

    # ---- summary
    lines = [f"cell types: {', '.join(cells)}",
             f"significance: BH FDR < {args.alpha} with tests x {args.n_cell_types} cell types",
             f"pairs significant in any cell type: {len(wide):,}",
             f"  shared by all: {(wide['class'] == 'shared_all').sum():,}",
             f"  partial (significant in some, not clearly null in others): {(wide['class'] == 'partial').sum():,}",
             f"  strictly specific (p > {args.null_p} in all others): {(wide['class'] == 'specific').sum():,}"]
    for c in cells:
        s = wide[wide["specific_to"] == c]
        lines.append(f"    {c}: {len(s):,}  (cis {int((s['acting'] == 'cis').sum()):,}, trans {int((s['acting'] == 'trans').sum()):,})")
    lines.append(f"difference tests (pairs significant in either cell type), diff FDR < {args.alpha}:")
    for (a, b), d in diffs.groupby(["cell_a", "cell_b"], sort=False):
        t = d["diff_type"].value_counts()
        lines.append(f"  {a} vs {b} ({d['diff_z'].notna().sum():,} tested, median null rho {np.nanmedian(d['rho']):.2f}): "
                     f"opposite {t.get('opposite', 0):,}, magnitude (>= {args.min_ratio:g}x) {t.get('magnitude', 0):,}, "
                     f"small {t.get('small', 0):,}, similar {t.get('similar', 0):,}")
        ta = d.loc[d["models_agree"], "diff_type"].value_counts()
        lines.append(f"    models agree (null z r >= {args.agree_rho:g}; {int(d['models_agree'].sum()):,} tests): "
                     f"opposite {ta.get('opposite', 0):,}, magnitude {ta.get('magnitude', 0):,}")
    for (a, b) in itertools.combinations(cells, 2):
        sub = gsim[(gsim.cell_a == a) & (gsim.cell_b == b)]
        lines.append(f"gene similarity {a} vs {b}: median weight r {sub['weight_corr'].median():.2f}, "
                     f"median null z r {sub['null_z_corr'].median():.2f}")
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    log("\n".join(lines))
    log(f"outputs in {out}")


if __name__ == "__main__":
    main()
