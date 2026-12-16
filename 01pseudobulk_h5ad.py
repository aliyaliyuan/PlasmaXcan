"""
Pseudobulk an .h5ad (e.g. a CELLxGENE / HLiCA download) per cell type x donor.

Python equivalent of 01pseudobulk_sample.Rmd for .h5ad input, so no Seurat
conversion is needed. Mirrors the Rmd's steps:
  1. keep cells with > 200 detected genes
  2. keep genes detected in >= 3 of those cells
  3. keep genes present in the Enformer metadata.csv
  4. split by cell type, skip cell types with < 3 cells
  5. sum raw counts per donor (= Seurat v5 AggregateExpression output)

Output: one pseudobulk_<celltype>.tsv per cell type (gene_name + one column per
donor). Healthy donors get a "ctrl_" prefix so 02make_ctPred_training_file.py
(which averages columns starting with "ctrl") works unchanged.

Reads the matrix in chunks straight from the HDF5 file, so the whole dataset
never has to fit in memory.

Usage:
  python 01pseudobulk_h5ad.py --h5ad data.h5ad --enformer-metadata metadata.csv \
      --outdir pseudobulk/ [--celltype-col cell_type] [--donor-col donor_id] \
      [--disease-col disease] [--healthy-value normal]
"""
import argparse
import os
import re

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp


def find_counts_group(f):
    """Return the HDF5 path holding raw integer counts (raw/X preferred)."""
    for path in ("raw/X", "X"):
        if path in f and isinstance(f[path], h5py.Group) and "data" in f[path]:
            sample = f[path]["data"][: min(100000, f[path]["data"].shape[0])]
            if sample.size and np.allclose(sample, np.round(sample)):
                return path
    raise ValueError("No raw integer count matrix found in raw/X or X")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5ad", required=True)
    p.add_argument("--enformer-metadata", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--celltype-col", default="cell_type")
    p.add_argument("--donor-col", default="donor_id")
    p.add_argument("--disease-col", default="disease")
    p.add_argument("--healthy-value", default="normal")
    p.add_argument("--min-genes", type=int, default=200)
    p.add_argument("--min-cells", type=int, default=3)
    p.add_argument("--chunk", type=int, default=50000)
    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # ---- metadata (obs/var only, matrix stays on disk) ----
    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs
    with h5py.File(args.h5ad, "r") as f:
        counts_path = find_counts_group(f)
    var = adata.raw.var if counts_path == "raw/X" else adata.var
    print(f"Cells: {adata.n_obs}  counts matrix: {counts_path}  genes: {var.shape[0]}")
    for col in (args.celltype_col, args.donor_col):
        if col not in obs.columns:
            raise SystemExit(f"Column '{col}' not in obs. Available: {list(obs.columns)}")

    # ---- Enformer gene matching (by Ensembl ID, fall back to symbol) ----
    enf = pd.read_csv(args.enformer_metadata)
    ens_ids = var.index.astype(str).str.split(".").str[0]
    symbols = var["feature_name"].astype(str) if "feature_name" in var else pd.Series(var.index, index=var.index)
    ens2name = dict(zip(enf["ensembl_gene_id"], enf["external_gene_name"]))
    name_set = set(enf["external_gene_name"])
    gene_names = []
    for e, s in zip(ens_ids, symbols):
        gene_names.append(ens2name.get(e, s if s in name_set else None))
    gene_names = np.array(gene_names, dtype=object)
    enf_cols = np.where(gene_names != None)[0]  # noqa: E711
    print(f"Genes in h5ad: {len(gene_names)}  in Enformer: {len(enf)}  common: {len(enf_cols)}")

    # ---- groups: celltype x donor ----
    ct = obs[args.celltype_col].astype(str).values
    donor = obs[args.donor_col].astype(str).values
    healthy = (obs[args.disease_col].astype(str).values == args.healthy_value
               if args.disease_col in obs.columns else np.ones(len(obs), bool))
    donor_label = np.where(healthy, "ctrl_" + pd.Series(donor).values, donor)

    with h5py.File(args.h5ad, "r") as f:
        g = f[counts_path]
        indptr = g["indptr"][:]
        n_feat = np.diff(indptr)  # genes detected per cell (nFeature_RNA)
        keep_cell = n_feat > args.min_genes
        print(f"Cells with > {args.min_genes} genes: {keep_cell.sum()} / {len(keep_cell)}")

        grp_keys = pd.Series(ct + "|||" + donor_label)
        grp_codes, grp_uniques = pd.factorize(grp_keys)
        n_grp = len(grp_uniques)

        sums = np.zeros((n_grp, len(enf_cols)), dtype=np.float64)
        detected = np.zeros(len(enf_cols), dtype=np.int64)  # cells with count > 0
        col_map = np.full(len(gene_names), -1, dtype=np.int64)
        col_map[enf_cols] = np.arange(len(enf_cols))

        n_cells = len(indptr) - 1
        for start in range(0, n_cells, args.chunk):
            stop = min(start + args.chunk, n_cells)
            lo, hi = indptr[start], indptr[stop]
            data = g["data"][lo:hi]
            idx = g["indices"][lo:hi]
            ptr = indptr[start:stop + 1] - lo
            X = sp.csr_matrix((data, idx, ptr), shape=(stop - start, len(gene_names)))
            kc = keep_cell[start:stop]
            X = X[kc][:, enf_cols]
            codes = grp_codes[start:stop][kc]
            G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                              shape=(n_grp, len(codes)))
            sums += (G @ X).toarray()
            detected += np.asarray((X > 0).sum(axis=0)).ravel()
            print(f"  processed cells {stop}/{n_cells}", flush=True)

    keep_gene = detected >= args.min_cells
    print(f"Enformer genes detected in >= {args.min_cells} cells: {keep_gene.sum()} / {len(keep_gene)}")
    names = gene_names[enf_cols][keep_gene]
    sums = sums[:, keep_gene]

    cells_per_grp = np.bincount(grp_codes[keep_cell], minlength=n_grp)
    grp_ct = np.array([k.split("|||")[0] for k in grp_uniques])
    grp_donor = np.array([k.split("|||")[1] for k in grp_uniques])

    summary = []
    for cell_type in sorted(set(grp_ct)):
        sel = np.where((grp_ct == cell_type) & (cells_per_grp > 0))[0]
        n = cells_per_grp[sel].sum()
        if n < 3:
            print(f"Skipping {cell_type}: too few cells ({n})")
            continue
        df = pd.DataFrame(sums[sel].T, columns=grp_donor[sel])
        df = df[sorted(df.columns)]
        # duplicate symbols (several Ensembl IDs -> same name): sum, like Seurat rownames
        df.insert(0, "gene_name", names)
        df = df.groupby("gene_name", sort=True).sum().reset_index()
        clean = re.sub(r"[^A-Za-z0-9_]", "_", cell_type)
        out = os.path.join(args.outdir, f"pseudobulk_{clean}.tsv")
        df.to_csv(out, sep="\t", index=False)
        n_ctrl = sum(c.startswith("ctrl_") for c in df.columns)
        summary.append((cell_type, int(n), len(sel), n_ctrl, df.shape[0]))
        print(f"Written: {out} ({df.shape[0]} genes x {df.shape[1]-1} donors, {n_ctrl} ctrl)")

    pd.DataFrame(summary, columns=["cell_type", "n_cells", "n_donors", "n_ctrl_donors", "n_genes"]) \
        .to_csv(os.path.join(args.outdir, "pseudobulk_summary.txt"), sep="\t", index=False)


if __name__ == "__main__":
    main()
