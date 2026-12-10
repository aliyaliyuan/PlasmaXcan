## Environment Setup

```
git clone https://github.com/aliyaliyuan/PlasmaXcan.git
cd PlasmaXcan
conda env create -f env.yml
conda activate scPrediXcan
```
You will need to activate the conda env to run any script in this pipeline. Do not forget (but you probably will, so if you get an error, just check if it's because you forgot to activate your conda env). 

## Data Acquisition 

I started with a Seurat object https://zenodo.org/records/14586466 . I used liver data acquired from single-cell eQTL experiments. The Seurat object I used was dervied from single-cell liver data available on GEO at https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289173 . For this pipeline, you need a Seurat object (.Rds) format, but .h5ad are also common single-cell data formats (especially if you are using data from the Human Cell Atlas). Conversion script pending. 

## Pre-processing Data

**Obtain the following data files:**
- metadata.csv from Geuvadis Enformer-dervied epigenetic features: https://zenodo.org/records/15477910
- Seurat object (.rds)

**Run the following scripts in this order**
- pseudobulk_sample.Rmd (requires editing script to change path files, each part is clearly indicated)
- make_ctPred_training_file.py (requires editing script to change path files, just 3 lines at beginning)

pseudobulk_sample.Rmd converts the single-cell data into pseudobulk data, which means it generates the gene expression for each gene in each cell population per individual sample in the data you chose. In my analysis, I only used controls so that I could generate models based on healthy cells. make_ctPred_training_file.py generates a ctPred training file (includes gene_name, chromosome, 5313 epigenomic features derived from deep learning model Enformer, mean_expression, and percentile). Percentile ranks the measured expression of each gene relative to the others. The features from Enformer are predicted locations of enhancers and promoters, which helps train the ctPred model by giving it more information to "learn" from. 

## ctPred

ctPred.py will generate the weights needed to generate the gene expression predictions. This will also produce a scatterplot that compares the observed genetic expression versus the predicted genetic expression of the model. If the data is of good quality, expect to see a positive linear association between observed and predicted expression. I got an average Spearman correlation of 0.80 for all 17 liver cell neural network models I generated. 

Below is an example of the scatterplot of the expression comparison of the periportal hepatoctye model I generated: 
<img width="2074" height="1638" alt="scPred_HG00096_periportal" src="https://github.com/user-attachments/assets/4b3f2f10-41a1-444d-b21a-53514811c1be" />

## l-ctPred



## References

https://github.com/hakyimlab/scPrediXcan
  ctPred.py is based on Tutorial.ipynb from this repository. Also, the env.yml was sourced from this repository 
  
https://github.com/hakyimlab/scPrediXcan/blob/master/Scripts/Enformer_epigenomic_features/Geuvadis_individuals_epigenome.txt
  Links to the Zenodo databases with the epigenetic features derived from deep learning model Enformer. They come in the form of .h5 files. 

  ell-type-specific gene expression models for the liver atlas (48 cell types),
turned into PredictDb models and tested against UKB-PPP protein GWAS with
S-PrediXcan.

```
 pseudobulk + IbG features ──► ctPred models (.pt)            [stage 0, done elsewhere]
                                   │
 Geuvadis Enformer .h5 (448) ──►  1. predict_h5.py ──► exp_csv/<cell>_predictions.csv
                                   │
 Geuvadis genotypes ───────────►  2. PredictDb Nextflow ──► l-ctpred/<cell>/filtered_db/*.db
                                   │
 UKB-PPP GWAS (2,895 OIDs) ────►  3. S-PrediXcan ──► spredixcan/output/<cell>_cell/
                                   │
                                  4. combine ► 5. cis/trans + FDR mapping ► 6. tile plots
```

Everything runs on this server (72 cores, ~470 GB RAM, shared). Long jobs go in
**tmux** or **nohup**, never only in a terminal or a Claude session.

---

## Folder layout

| Path | What it holds |
|---|---|
| `ctPred_model/scPred_<cell>.pt` | 48 trained ctPred models (one per cell type) |
| `pseudobulk/pseudobulk_<cell>.tsv` | observed pseudobulk counts per cell type (training target) |
| `IbG/` | example processed IbG training input |
| `hlica_eb7c9548.h5ad` | the single-cell atlas |
| `exp_csv/` | stage 1: predicted expression, 19,563 genes × 448 Geuvadis samples per cell type |
| `exp_csv/run_all_celltypes.sh` | stage 1 launcher |
| `exp_csv/spearman_corr/` | QC analyses comparing cell types (see [Analyses](#analyses)) |
| `NEXTFLOW/` | stage 2 launchers, per-run folders (`runs/<cell>/`) and Cycling test run |
| `NEXTFLOW/ANALYSIS/` | rho_avg distribution of the PredictDb models |
| `l-ctpred/<cell>/` | stage 2 results: `filtered_db/predict_db_Model_training_filtered.{db,txt.gz}` |
| `spredixcan/` | stages 3–6 (own README: `spredixcan/README.md`) |
| `sc_predixcan_on_rocks/` | original SGE/ROCKS-cluster version of stages 3–5, kept for reference |

## Cell types

Nine representative cell types, one per lineage, go through stages 2–6:

| Lineage | Cell type (file name) |
|---|---|
| Hepatocyte | `Periportal_Hepatocyte` |
| Cholangiocyte | `Keratin` |
| Endothelial | `LSEC` |
| Mesenchymal | `CUX2__Hepatic_Stellate_Cell` |
| Myeloid | `Classical_Monocytes` |
| DC | `pDC` |
| T/NK | `CD8_T_Cell` |
| B | `B_Cell` |
| Plasma B | `Plasma_B_Cell` |

`Cycling` was run through stage 2 as a test (`NEXTFLOW/Cycling/`). Stage 1
predictions exist for all 48 cell types.

---

## Software

| Used by | Environment |
|---|---|
| Stage 1 (`predict_h5.py`), analyses | conda env **`scPrediXcan`** (python 3.10, torch 2.4): `~/anaconda3/envs/scPrediXcan/bin/python` |
| Stage 2 (Nextflow) | Java 17 at `~/java17/jdk-17.0.12`, `NXF_VER=25.04.0`, pipeline `~/PredictDb-nextflow/main.nf` (set inside the scripts) |
| Stage 3 (S-PrediXcan) | conda env **`imlabtools`** (python 3.8, numpy 1.23, pandas 1.5), MetaXcan at `/usr/local/bin/MetaXcan`; `spredixcan/00setup_env.sh` creates/checks it |
| Stages 4–5 | `/usr/bin/Rscript` with argparse, data.table, qvalue, biomaRt |

Use the `scPrediXcan` env for stage 1, not base anaconda: base has a different
torch version, so predictions would not match the existing ones.

---

## Stage 0 — ctPred models (done elsewhere)

The 48 `ctPred_model/scPred_<cell>.pt` models were trained outside this folder
and copied in. Training uses `~/scPrediXcan/Scripts/ctPred/ctPred_train.py`
with a JSON parameter file (example: `ctPred_train.json`: chromosome-based
train/valid/test split) on IbG inputs (`gene_name, chromo, feature_0 …`
epigenomic features + pseudobulk expression).

> **TODO (Aliya):** add the commands/scripts used to make `pseudobulk/*.tsv`
> from the atlas and to train the 48 ATLAS models, and where that was run.

Before using newly copied models, check they are intact (the server has had
file corruption after an overheating crash):
```bash
~/anaconda3/envs/scPrediXcan/bin/python -c "import zipfile,glob;[print(f, zipfile.ZipFile(f).testzip() or 'ok') for f in glob.glob('ctPred_model/*.pt')]"
```

## Stage 1 — predict expression in Geuvadis

Script: `~/scPrediXcan/Scripts/ctPred/predict_h5.py` · launcher: `exp_csv/run_all_celltypes.sh`

Inputs:
- `--model_path ctPred_model/scPred_<cell>.pt`
- `--input_folder /home/aliya/Liver/Geuvadis` (448 Enformer `.h5` files, ~698 GB; each has 19,563 genes × (4, 5313))
- `--ref_csv /home/aliya/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv`

```bash
cd ~/ATLAS
./exp_csv/run_all_celltypes.sh        # starts one nohup job per model that has no CSV yet
tail -c 100 exp_csv/*_predictions.log # progress
```
- Skips any cell type whose `exp_csv/<cell>_predictions.csv` exists. A job writes
  its CSV only at the end; if one crashes, delete any partial CSV and re-run.
- Output: `exp_csv/<cell>_predictions.csv` (`NAME` = Ensembl ID, then 448 sample
  columns) and `exp_csv/<cell>_predictions.log` (ends with `Completed in …`,
  `Genes: 19563, Samples: 448`, `Unmatched regions: 0`).
- **Time:** about 21–22 h whether 1 or 36 models run at once. The bottleneck is
  reading the Geuvadis files from the hard-drive RAID, not CPU. Starting all
  models together is best: they read the same files in lockstep and share the
  page cache. ~1.1 GB RAM per job.

## Stage 2 — PredictDb models (Nextflow)

Scripts in `NEXTFLOW/`:

| Script | Use |
|---|---|
| `run_batches.sh <cell> [<cell> …]` | **main launcher**: runs cell types 3 at a time; results to `l-ctpred/<cell>/`; skips cell types that already have a `.db` |
| `queue_after_predictions.sh <cell> …` | waits for stage 1 of those cell types to finish (and for the main queue's last batch) then calls `run_batches.sh` |
| `run_nextflow.sh <cell>` | single run, results to `NEXTFLOW/<cell>/` (used for the Cycling test) |

Shared inputs (all in `/home/aliya/Liver/NEXTFLOW/`): `gencode.v49.annotation.gtf`,
`all_chrs.snp_annot_v1.txt`, `all_chrs.geno_v1.txt` (22 GB); `--nfolds 3`,
`--max_cpus 40`.

```bash
cd ~/ATLAS/NEXTFLOW
tmux new -d -s nf_batches "./run_batches.sh Periportal_Hepatocyte Keratin LSEC 2>&1 | tee batches.log; exec bash"
cat batches.log                                   # start/finish per cell type
tail runs/<cell>/nextflow_console.log             # one run's progress
```
- Each cell type launches from its own folder `runs/<cell>/`, so simultaneous
  runs don't share a `work/` folder or run history. (`exp_csv/spearman_corr/*.py`
  read the list of cell types from `runs/`, so keep those folders.)
- **Time:** ~11.5 h for one cell type alone; a batch of 3 took 11–14 h.
- **Resources:** training is one R process per chromosome, each 2–14 GB; one run
  peaks at ~65–85 GB, so 3 at once fits. Each run leaves ~32 GB in
  `runs/<cell>/work/`; delete it once the `.db` is checked (only needed for
  Nextflow `-resume`).
- **Check:** `sqlite3 l-ctpred/<cell>/filtered_db/*.db "select count(*) from extra"`
  gives ~18,550 genes (~1.93 M rows in `weights`).
- The warning `Output tuple must define at least two elements` is from the
  pipeline itself and harmless.

## Stages 3–6 — S-PrediXcan, combine, mapping, plots

All in `spredixcan/`; full details, monitoring and resource tables are in
`spredixcan/README.md`. Paths and defaults are in `spredixcan/config.sh`
(models are read from `~/ATLAS/l-ctpred`, GWAS from `/home/claudia/ukbio/euro_amer`).

```bash
cd ~/ATLAS/spredixcan
bash 00setup_env.sh                                              # once

# 3. S-PrediXcan: every OID in oids.txt for one cell type (skips finished OIDs)
bash tmux_submit.sh spx_B_Cell run_cell.sh -j 5 B_Cell
bash missing_oid.sh B_Cell                                       # after it finishes
bash tmux_submit.sh spx_B_redo run_cell.sh -f oids_B_Cell_missing.txt B_Cell

# 4. combine + filter (p<0.05 and Bonferroni) -> filtered_output/
bash tmux_submit.sh combine_B combine.sh B_Cell

# 5. cis/trans annotation + per-cell-type q-values (GRCh38) -> mapping/
bash tmux_submit.sh mapping_B 03mapping.sh --cell_type B_Cell

# 6. tile plots -> plots/tile_<cell>.png (+ .tsv of plotted rows)
bash tmux_submit.sh plots_B 04tile_plot.sh --cell_type B_Cell
```
- **Complete** = 2,895 output CSVs per cell type (`oids.txt` has 2,896 lines, but
  OID21327 is listed twice).
- **Resources:** each job is single-threaded, ~33 min, **~19–20 GB RAM**. RAM is the
  limit: `-j 5` per cell type (3 cell types at once ≈ 300 GB) has been the
  setting on the shared server. One cell type at `-j 5` takes ~13 days.
- **Changing `-j` on a running cell type:** don't kill jobs (a partial CSV would be
  skipped later). Send `kill -HUP <parallel pid>` (no new jobs start, running
  ones finish), then `bash relaunch_fewer_jobs.sh <N_JOBS> <cell>:<parallel pid> …`
  waits for the drain and restarts that cell type at the new `-j`.
- `03mapping.R` uses GRCh38 gene coordinates to match the Olink protein map,
  computes q-values per cell type, and caches biomaRt in
  `mapping/mapped_genes_GRCh38.txt`. The older pooled-FDR version is
  `03mapping_v1_pooledFDR.R`.
- `04tile_plot.py --fdr-method bh_celltypes` (default, BH × 9 cell types) or
  `--fdr-method qvalue` (the mapping q-values).

---

## Analyses

| Script | Output | Question |
|---|---|---|
| `NEXTFLOW/ANALYSIS/rho_avg_density.py` | `rho_avg_summary.csv`, `rho_avg_by_gene.csv`, `rho_avg_density.png` | rho_avg distribution of the 9 PredictDb models (medians 0.838–0.842) |
| `exp_csv/spearman_corr/spearman_celltypes.py` | `spearman_*_celltypes.{csv,png,pdf}`, `mean_expression_per_celltype.csv` | how similar are cell types' mean predicted expression? (run first: others read its means) |
| `exp_csv/spearman_corr/spearman_pseudobulk.py` | `spearman_pseudobulk_*` | same on the observed pseudobulk |
| `exp_csv/spearman_corr/pred_vs_pseudobulk.py` | `pred_vs_pseudobulk_*` | does each model match its own cell type's pseudobulk best? |
| `exp_csv/spearman_corr/per_gene_across_individuals.py` | `per_gene_across_individual_rho_median_nextflow.csv` | per gene, how correlated are two cell types' predictions across the 448 people? |
| `exp_csv/spearman_corr/per_gene_divergence_table.py` | `per_gene_divergence_nextflow.csv`, `per_gene_pairwise_rho_nextflow.csv.gz` | which genes are predicted distinctly per cell type? |

Run with `~/anaconda3/envs/scPrediXcan/bin/python <script>`.

---

## Status (2026-12-10)

| Stage | Done | Remaining |
|---|---|---|
| 1. Predictions | all 48 cell types | — |
| 2. PredictDb | 9 cell types + Cycling | 38 other cell types have predictions but no Nextflow run |
| 3. S-PrediXcan | Periportal_Hepatocyte, Keratin, LSEC (2,895/2,895) | running: CUX2__Hepatic_Stellate_Cell, Classical_Monocytes, pDC (~1,950/2,895); not started: CD8_T_Cell, B_Cell, Plasma_B_Cell |
| 4. Combine | Periportal_Hepatocyte, Keratin, LSEC | the other 6 after stage 3 |
| 5. Mapping | Periportal_Hepatocyte, Keratin, LSEC | the other 6 after stage 4 |
| 6. Tile plots | Periportal_Hepatocyte, Keratin, LSEC | the other 6 after stage 5 |

## Server notes

- **Check before launching:** `free -g`, `htop`, `tmux ls`. Other people use this machine.
- **Disk:** `/home` is a hard-drive RAID (slow random reads); `/` (incl. `/tmp`) is an SSD.
- **tmux:** detach is `Ctrl-b` then `d` (not together). If your terminal grabs `Ctrl-b`
  (VS Code does), detach from another shell: `tmux detach-client -s <session>`.
- After the 2026 overheating crash, some Python files in base anaconda were
  corrupted (pandas, statsmodels; reinstalled 2026-11-10). The `scPrediXcan`
  env and the model/input files checked out clean. If imports fail with
  `bad marshal data`, suspect corruption again.

