# Positive control: does each protein's own (cis) gene give its strongest S-PrediXcan signal
# in the cell type that actually expresses that gene (observed pseudobulk)?
import glob, os, re, warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
H = os.path.expanduser("~"); OUT = f"{H}/ATLAS/exp_csv/spearman_corr/positive_control"
SP = f"{H}/ATLAS/spredixcan/output"
cells = sorted(d[:-5] for d in os.listdir(SP) if d.endswith("_cell"))
omap = pd.read_csv("/home/claudia/ukbio/olink_protein_map_3k_v1.tsv", sep="\t")[["OlinkID", "Assay", "ensembl_id"]].drop_duplicates("OlinkID")
rows = []
for ct in cells:
    for f in glob.glob(f"{SP}/{ct}_cell/ukb_*_predixcan_output.csv"):
        oid = re.search(r"ukb_(OID\d+)_", f).group(1)
        rows.append((oid, ct, f))
F = pd.DataFrame(rows, columns=["oid", "ct", "f"])
common = F.groupby("oid").ct.nunique().loc[lambda s: s == len(cells)].index
F = F[F.oid.isin(common)].merge(omap, left_on="oid", right_on="OlinkID")
print(f"cell types with results: {cells}; proteins in all: {len(common)}; mapped to a gene: {F.oid.nunique()}")
cis = []
for r in F.itertuples():
    d = pd.read_csv(r.f, usecols=["gene", "gene_name", "zscore", "pvalue", "pred_perf_r2"])
    d["gene"] = d.gene.str.replace(r"\..*", "", regex=True)
    hit = d[d.gene == r.ensembl_id]
    cis.append((r.oid, r.Assay, r.ensembl_id, r.ct,
                hit.zscore.iloc[0] if len(hit) else np.nan, hit.pvalue.iloc[0] if len(hit) else np.nan))
C = pd.DataFrame(cis, columns=["oid", "protein", "gene", "ct", "z", "p"])
Z = C.pivot_table(index=["oid", "protein", "gene"], columns="ct", values="z").dropna().reset_index()
print(f"proteins whose cis gene has a model in all {len(cells)} cell types: {len(Z)}")

# observed cell-type specificity of the cis gene (pseudobulk log-CPM, gene-centered across all 48 cell types)
obs = {}
for ct in cells:
    X = pd.read_csv(f"{H}/ATLAS/pseudobulk/pseudobulk_{ct}.tsv", sep="\t", index_col=0); X = X.loc[:, X.sum() > 0]
    obs[ct] = np.log1p(X / X.sum() * 1e6).mean(1)
allobs = {}
for f in glob.glob(f"{H}/ATLAS/pseudobulk/pseudobulk_*.tsv"):
    X = pd.read_csv(f, sep="\t", index_col=0); X = X.loc[:, X.sum() > 0]
    allobs[os.path.basename(f)[11:-4]] = np.log1p(X / X.sum() * 1e6).mean(1)
allobs = pd.DataFrame(allobs)
mp = pd.read_csv(f"{H}/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv").drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id").external_gene_name
Z["symbol"] = Z.gene.map(mp)
spec = allobs.sub(allobs.mean(1), axis=0)[cells]  # how much higher than the 48-cell-type average
Z = Z.merge(spec.add_prefix("obs_").reset_index().rename(columns={"gene_name": "symbol", "index": "symbol"}), on="symbol", how="left")
div = pd.read_csv(f"{H}/ATLAS/exp_csv/spearman_corr/per_gene_pairwise_rho_nextflow.csv.gz")
div = div[div.ct1.isin(cells) & div.ct2.isin(cells)].groupby("gene").rho_across_individuals.min().rename("min_pair_rho_these")
Z = Z.merge(div, left_on="gene", right_index=True, how="left")
Z["top_z_ct"] = Z[cells].abs().idxmax(1)
oc = [f"obs_{c}" for c in cells]; ok = Z[oc].notna().all(1)
Z["top_obs_ct"] = pd.Series(pd.NA, index=Z.index, dtype=object)
Z.loc[ok, "top_obs_ct"] = Z.loc[ok, oc].idxmax(1).str[4:].astype(object)
Z["sig_any"] = (Z[cells].abs() > 4.56).any(axis=1)  # ~ p<5e-6, rough Bonferroni over ~10k genes
Z.to_csv(f"{OUT}/cis_gene_z_by_celltype.csv", index=False, float_format="%.4g")

def report(D, label):
    D = D.dropna(subset=["top_obs_ct"])
    if len(D) == 0: print(f"\n[{label}] n=0"); return
    agree = (D.top_z_ct == D.top_obs_ct).mean()
    print(f"\n[{label}] n={len(D)}: strongest |z| in the observed top-expressing cell type: {agree:.1%} (chance = {1/len(cells):.0%})")
    print(pd.crosstab(D.top_obs_ct, D.top_z_ct, rownames=["observed highest"], colnames=["strongest |z|"]).to_string())

report(Z[Z.sig_any], "cis gene significant in >=1 cell type")
strong = Z[Z.sig_any & ok & (Z[[f"obs_{c}" for c in cells]].max(1) - Z[[f"obs_{c}" for c in cells]].apply(lambda r: r.nlargest(2).iloc[-1], axis=1) > 1)]
report(strong, "... and clearly cell-type-specific in pseudobulk (top beats 2nd by >1 log-CPM)")
report(Z[Z.sig_any & (Z.min_pair_rho_these < 0.5)], "... and predictions diverge between these cell types (min pair rho < 0.5)")

classic = ["ALB","APOA1","APOA2","APOB","APOC3","APOE","APOH","APOM","AHSG","FGA","FGB","FGG","CRP","SERPINA1","SERPINA3","SERPINC1",
           "TF","HP","HPX","C3","C5","CFB","CFH","F2","F7","F9","F10","PLG","KNG1","HRG","AGT","ITIH1","ITIH2","ITIH3","ORM1","ORM2",
           "TTR","RBP4","AMBP","APCS","SAA1","SAA4","LPA","FETUB","HAMP","ANGPTL3","PCSK9","LCAT","GC","AFM","CP","SHBG","IGFBP1","FGF21","HPR"]
K = Z[Z.symbol.isin(classic)]
print(f"\nClassic liver-secreted proteins present: {len(K)}")
print(K[["protein", "symbol"] + cells + ["top_z_ct", "min_pair_rho_these"]].round(2).sort_values("protein").to_string(index=False))
