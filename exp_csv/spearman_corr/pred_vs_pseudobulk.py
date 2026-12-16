# Does each model's predicted gene mean match its OWN cell type's pseudobulk better than other cell types'?
#  (a) raw: Spearman(pred mean of model X, observed mean of cell type Y) across genes
#  (b) specific: same, after subtracting each gene's mean across the 48 cell types (pred & observed separately)
import glob, os, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np, seaborn as sns, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
H = os.path.expanduser("~"); OUT = f"{H}/ATLAS/exp_csv/spearman_corr"
NF = sorted(os.listdir(f"{H}/ATLAS/NEXTFLOW/runs"))
pred = pd.read_csv(f"{OUT}/mean_expression_per_celltype.csv", index_col=0)
obs = {}
for f in sorted(glob.glob(f"{H}/ATLAS/pseudobulk/pseudobulk_*.tsv")):
    X = pd.read_csv(f, sep="\t", index_col=0); X = X.loc[:, X.sum() > 0]
    obs[os.path.basename(f)[11:-4]] = np.log1p(X / X.sum() * 1e6).mean(axis=1)
obs = pd.DataFrame(obs)
mp = pd.read_csv(f"{H}/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv")[["ensembl_gene_id", "external_gene_name"]].dropna()
mp = mp[~mp.external_gene_name.duplicated(keep=False) & ~mp.ensembl_gene_id.duplicated(keep=False)]
mp = mp[mp.ensembl_gene_id.isin(pred.index) & mp.external_gene_name.isin(obs.index)]
P = pred.loc[mp.ensembl_gene_id].set_axis(mp.external_gene_name.values)
O = obs.loc[mp.external_gene_name]
cts = sorted(set(P.columns) & set(O.columns)); P, O = P[cts], O[cts]
print(f"genes matched: {len(P)}; cell types: {len(cts)}")

def cross(A, B):
    rA, rB = A.rank(), B.rank()
    rA = (rA - rA.mean()) / rA.std(); rB = (rB - rB.mean()) / rB.std()
    return pd.DataFrame(rA.T.values @ rB.values / (len(A) - 1), index=cts, columns=cts)

order = pd.read_csv(f"{OUT}/spearman_pseudobulk_all_celltypes.csv", index_col=0)
order = [c for c in sns.clustermap(order, figsize=(2,2)).data2d.index if c in cts]; plt.close("all")
res = {}
for tag, A, B in [("raw", P, O), ("specific", P.sub(P.mean(1), axis=0), O.sub(O.mean(1), axis=0))]:
    C = cross(A, B).loc[order, order]; C.to_csv(f"{OUT}/pred_vs_pseudobulk_{tag}.csv")
    own_rank = pd.Series({c: int((C.loc[c] > C.loc[c, c]).sum()) + 1 for c in order})
    res[tag] = pd.DataFrame({"own_rho": np.diag(C), "best_rho": C.max(1), "best_match": C.idxmax(1), "own_rank_of_48": own_rank})
    for cols, nm, sz in [(order, "all", 18), ([c for c in order if c in NF], "nextflow", 9)]:
        sub = C.loc[cols, cols]
        fig, ax = plt.subplots(figsize=(sz, sz * 0.85))
        kw = dict(cmap="RdBu_r", center=0) if tag == "specific" else dict(cmap="viridis")
        sns.heatmap(sub, ax=ax, annot=len(cols) <= 12, fmt=".2f", xticklabels=True, yticklabels=True,
                    cbar_kws={"label": "Spearman ρ across genes"}, **kw)
        for i in range(len(cols)): ax.add_patch(Rectangle((i, i), 1, 1, fill=False, ec="black", lw=2))
        ax.set_ylabel("Model (predicted mean)"); ax.set_xlabel("Observed pseudobulk cell type")
        ax.set_title(f"Predicted vs observed, {'gene-centered (cell-type-specific part)' if tag=='specific' else 'raw means'}\n"
                     f"{len(P)} genes; boxes = own cell type")
        fig.savefig(f"{OUT}/pred_vs_pseudobulk_{tag}_{nm}.png", dpi=200, bbox_inches="tight"); plt.close(fig)
S = pd.concat(res, axis=1); S.to_csv(f"{OUT}/pred_vs_pseudobulk_summary.csv")
pd.set_option("display.width", 250)
print(S.round(3).to_string())
for tag in res:
    r = res[tag]
    print(f"\n[{tag}] own cell type is best match for {(r.own_rank_of_48==1).sum()}/{len(r)}; median own rank {r.own_rank_of_48.median()}; "
          f"median own rho {r.own_rho.median():.3f}")
