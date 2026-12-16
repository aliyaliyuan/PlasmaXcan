import glob, os, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np, seaborn as sns, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP = os.path.expanduser("~/ATLAS/exp_csv")
OUT = os.path.join(EXP, "spearman_corr")
NF = sorted(os.listdir(os.path.expanduser("~/ATLAS/NEXTFLOW/runs")))

# mean predicted expression per gene across all samples, one column per cell type
means = {}
for f in sorted(glob.glob(f"{EXP}/*_predictions.csv")):
    ct = os.path.basename(f).replace("_predictions.csv", "")
    means[ct] = pd.read_csv(f, index_col=0).mean(axis=1)
M = pd.DataFrame(means).dropna()
M.to_csv(f"{OUT}/mean_expression_per_celltype.csv")
print("genes x celltypes:", M.shape)

def plot(cols, name, size):
    rho = M[cols].corr(method="spearman")
    rho.to_csv(f"{OUT}/spearman_{name}.csv")
    g = sns.clustermap(rho, cmap="viridis", figsize=(size, size), annot=len(cols) <= 12,
                       fmt=".3f", annot_kws={"size": 9}, linewidths=0.3 if len(cols) <= 12 else 0,
                       xticklabels=True, yticklabels=True, cbar_kws={"label": "Spearman ρ"})
    g.fig.suptitle(f"Spearman correlation of mean predicted expression ({len(cols)} cell types, {len(M)} genes)", y=1.01)
    g.savefig(f"{OUT}/spearman_{name}.png", dpi=200, bbox_inches="tight")
    g.savefig(f"{OUT}/spearman_{name}.pdf", bbox_inches="tight")
    off = rho.where(~np.eye(len(rho), dtype=bool)).stack()
    print(name, "off-diagonal rho: min %.4f median %.4f max %.4f" % (off.min(), off.median(), off.max()))

plot(list(M.columns), "all_celltypes", 18)
missing = [c for c in NF if c not in M.columns]
assert not missing, missing
plot(NF, "nextflow_celltypes", 9)
