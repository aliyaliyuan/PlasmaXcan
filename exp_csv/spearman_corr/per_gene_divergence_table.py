# Per-gene table of how distinct each NEXTFLOW cell type's predictions are across the 448 individuals.
# Outputs (in this dir):
#   per_gene_pairwise_rho_nextflow.csv.gz  long: gene x cell-type pair, Spearman across individuals
#   per_gene_divergence_nextflow.csv       wide: one row per gene, for each cell type
#        maxrho_<ct>   = highest across-individual rho between <ct> and any of the other 8
#        distinct_<ct> = maxrho_<ct> < THRESH  (prediction differs from every other cell type)
#        rho_avg_<ct>  = PredictDb CV rho_avg (NaN = no model in the filtered db)
import os, itertools, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
from scipy.stats import rankdata
THRESH = 0.5
H = os.path.expanduser("~"); EXP = f"{H}/ATLAS/exp_csv"; OUT = f"{EXP}/spearman_corr"
NF = sorted(os.listdir(f"{H}/ATLAS/NEXTFLOW/runs"))
D = {ct: pd.read_csv(f"{EXP}/{ct}_predictions.csv", index_col=0) for ct in NF}
genes = D[NF[0]].index; samples = D[NF[0]].columns
Z = {}
for ct in NF:
    r = np.apply_along_axis(rankdata, 1, D[ct].loc[genes, samples].values)
    r = r - r.mean(1, keepdims=True); Z[ct] = r / np.sqrt((r**2).sum(1, keepdims=True))
pair = {}
for a, b in itertools.combinations(NF, 2):
    pair[(a, b)] = (Z[a] * Z[b]).sum(1)
long = pd.DataFrame([(g, a, b, v) for (a, b), arr in pair.items() for g, v in zip(genes, arr)],
                    columns=["gene", "ct1", "ct2", "rho_across_individuals"])
sym = pd.read_csv(f"{H}/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv").drop_duplicates("ensembl_gene_id") \
        .set_index("ensembl_gene_id")["external_gene_name"]
ra = pd.read_csv(f"{H}/ATLAS/NEXTFLOW/ANALYSIS/rho_avg_by_gene.csv").pivot_table(index="gene", columns="cell_type", values="rho_avg")
long.insert(1, "symbol", long.gene.map(sym))
long["ct1_in_db"] = [ra.get(a, pd.Series()).get(g, np.nan) == ra.get(a, pd.Series()).get(g, np.nan) for g, a in zip(long.gene, long.ct1)]
long["ct2_in_db"] = [ra.get(b, pd.Series()).get(g, np.nan) == ra.get(b, pd.Series()).get(g, np.nan) for g, b in zip(long.gene, long.ct2)]
long.to_csv(f"{OUT}/per_gene_pairwise_rho_nextflow.csv.gz", index=False, float_format="%.4f")

W = pd.DataFrame(index=genes); W.index.name = "gene"; W["symbol"] = W.index.map(sym)
allp = np.column_stack(list(pair.values()))
W["min_pair_rho"] = allp.min(1); W["median_pair_rho"] = np.median(allp, 1)
W[f"n_pairs_rho<{THRESH}"] = (allp < THRESH).sum(1)
for ct in NF:
    others = np.column_stack([v for (a, b), v in pair.items() if ct in (a, b)])
    W[f"maxrho_{ct}"] = others.max(1)
    W[f"distinct_{ct}"] = W[f"maxrho_{ct}"] < THRESH
    W[f"rho_avg_{ct}"] = ra[ct].reindex(genes).values if ct in ra else np.nan
W["n_distinct_celltypes"] = W[[f"distinct_{c}" for c in NF]].sum(1)
W.to_csv(f"{OUT}/per_gene_divergence_nextflow.csv", float_format="%.4f")
print(f"{len(W)} genes, {len(long)} gene-pair rows")
print(f"\ngenes whose prediction in <ct> differs (rho<{THRESH}) from ALL other 8, and <ct> has a db model:")
for ct in NF:
    m = W[f"distinct_{ct}"] & W[f"rho_avg_{ct}"].notna()
    print(f"  {ct:30s} {m.sum():5d}")
print("\ngenes with >=1 distinct cell type:", (W.n_distinct_celltypes > 0).sum())
