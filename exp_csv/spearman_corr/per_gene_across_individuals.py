# For each gene: Spearman across the 448 individuals between two cell types' predictions.
# If ~1, S-PrediXcan will give near-identical associations for those cell types.
import os, itertools, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
from scipy.stats import rankdata
EXP = os.path.expanduser("~/ATLAS/exp_csv"); OUT = f"{EXP}/spearman_corr"
NF = sorted(os.listdir(os.path.expanduser("~/ATLAS/NEXTFLOW/runs")))
D = {ct: pd.read_csv(f"{EXP}/{ct}_predictions.csv", index_col=0) for ct in NF}
genes = D[NF[0]].index; samples = D[NF[0]].columns
R = {ct: np.apply_along_axis(rankdata, 1, D[ct].loc[genes, samples].values) for ct in NF}
sd = pd.DataFrame({ct: D[ct].loc[genes].std(axis=1) for ct in NF})
print("median across-individual SD of predicted expression per cell type:\n", sd.median().round(4).to_string())
rows = []
med = pd.DataFrame(1.0, index=NF, columns=NF)
for a, b in itertools.combinations(NF, 2):
    x = R[a] - R[a].mean(1, keepdims=True); y = R[b] - R[b].mean(1, keepdims=True)
    r = (x * y).sum(1) / np.sqrt((x**2).sum(1) * (y**2).sum(1))
    med.loc[a, b] = med.loc[b, a] = np.nanmedian(r)
    rows.append((a, b, np.nanmedian(r), np.nanmean(r > 0.9), np.nanmean(r < 0.5)))
med.to_csv(f"{OUT}/per_gene_across_individual_rho_median_nextflow.csv")
df = pd.DataFrame(rows, columns=["ct1", "ct2", "median_rho", "frac_genes_rho>0.9", "frac_genes_rho<0.5"]).sort_values("median_rho")
print(df.round(3).to_string(index=False))
