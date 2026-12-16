# Spearman between cell types on ORIGINAL pseudobulk (CPM -> mean per gene -> rank), i.e. the training-target view
import glob, os, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np, seaborn as sns, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
PB = os.path.expanduser("~/ATLAS/pseudobulk"); OUT = os.path.expanduser("~/ATLAS/exp_csv/spearman_corr")
NF = sorted(os.listdir(os.path.expanduser("~/ATLAS/NEXTFLOW/runs")))
means = {}
for f in sorted(glob.glob(f"{PB}/pseudobulk_*.tsv")):
    ct = os.path.basename(f)[len("pseudobulk_"):-4]
    X = pd.read_csv(f, sep="\t", index_col=0)
    X = X.loc[:, X.sum() > 0]
    cpm = X / X.sum() * 1e6
    means[ct] = np.log1p(cpm).mean(axis=1)
M = pd.DataFrame(means).dropna()
M.rank(pct=True).to_csv(f"{OUT}/pseudobulk_percentile_rank_per_celltype.csv")
print("genes x celltypes:", M.shape)
for cols, name, size in [(list(M.columns), "pseudobulk_all_celltypes", 18), (NF, "pseudobulk_nextflow_celltypes", 9)]:
    rho = M[cols].corr(method="spearman"); rho.to_csv(f"{OUT}/spearman_{name}.csv")
    g = sns.clustermap(rho, cmap="viridis", figsize=(size, size), annot=len(cols) <= 12, fmt=".2f",
                       xticklabels=True, yticklabels=True, cbar_kws={"label": "Spearman ρ"})
    g.fig.suptitle(f"Spearman, ORIGINAL pseudobulk ({len(cols)} cell types, {len(M)} genes)", y=1.01)
    g.savefig(f"{OUT}/spearman_{name}.png", dpi=200, bbox_inches="tight")
    off = rho.where(~np.eye(len(rho), dtype=bool)).stack()
    print(name, "off-diag rho min %.3f median %.3f max %.3f" % (off.min(), off.median(), off.max()))
