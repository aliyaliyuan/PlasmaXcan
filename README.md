
<img width="2074" height="1638" alt="logo" src="https://github.com/aliyaliyuan/PlasmaXcan/blob/main/logo.png" />

## New to scPrediXcan?
Check out this DataCamp-style tutorial for the single cell PrediXcan pipeline
https://aliyaliyuan.github.io/scPrediCamp/#course 

## Original scPrediXcan creator Dr. Yichao (Charles) Zhou's repo: https://github.com/hakyimlab/scPrediXcan

## Overview

https://github.com/aliyaliyuan/PlasmaXcan/blob/main/tutorial/2.png

<img width="2074" height="1638" alt="logo" src="https://github.com/aliyaliyuan/PlasmaXcan/blob/main/logo.png](https://github.com/aliyaliyuan/PlasmaXcan/blob/main/tutorial/2.png" />
<img width="2074" height="1638" alt="logo" src="https://github.com/aliyaliyuan/PlasmaXcan/blob/main/logo.png](https://github.com/aliyaliyuan/PlasmaXcan/blob/main/tutorial/3.png" />
<img width="2074" height="1638" alt="logo" src="https://github.com/aliyaliyuan/PlasmaXcan/blob/main/logo.png](https://github.com/aliyaliyuan/PlasmaXcan/blob/main/tutorial/4.png" />

## Environment Setup

```
git clone https://github.com/aliyaliyuan/PlasmaXcan.git
cd PlasmaXcan
conda env create -f env.yml
conda activate scPrediXcan
```
You will need to activate the conda env to run any script in this pipeline. Do not forget (but you probably will, so if you get an error, just check if it's because you forgot to activate your conda env). 

## Data Acquisition 

I started with a Seurat object https://zenodo.org/records/14586466 . I used liver data acquired from single-cell eQTL experiments. The Seurat object I used was dervied from single-cell liver data available on GEO at https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289173 . The pipeline accepts either a Seurat object (.rds) or an .h5ad file (common for Human Cell Atlas / CELLxGENE data). For .h5ad input, use `01pseudobulk_h5ad.py` instead of the .Rmd; no conversion to Seurat is needed.

The ATLAS models (see [Stage 0](#stage-0--ctpred-models)) were trained on the **Human Liver Cell Atlas (HLiCA)**, downloaded as .h5ad files from the CZ CELLxGENE Discover collection https://cellxgene.cziscience.com/collections/059202e1-1f1b-483f-9151-f3a25a380c39 (publication: https://doi.org/10.64898/2026.06.30.735539). 

## Pre-processing Data

**Obtain the following data files:**
- metadata.csv from Geuvadis Enformer-dervied epigenetic features: https://zenodo.org/records/15477910
- Gene_epigenomics_v0.csv (Enformer epigenomic features of protein-coding genes, from the scPrediXcan Box folder linked in https://github.com/hakyimlab/scPrediXcan)
- Seurat object (.rds) or .h5ad

**Run the following scripts in this order**
- 01pseudobulk_sample.Rmd (requires editing script to change path files, each part is clearly indicated) **or**, for .h5ad input, 01pseudobulk_h5ad.py (takes command-line arguments; see [Stage 0](#stage-0--ctpred-models))
- 02make_ctPred_training_file.py (requires editing script to change path files, just 3 lines at beginning)

pseudobulk_sample.Rmd converts the single-cell data into pseudobulk data, which means it generates the gene expression for each gene in each cell population per individual sample in the data you chose. In my analysis, I only used controls so that I could generate models based on healthy cells. make_ctPred_training_file.py generates a ctPred training file (includes gene_name, chromosome, 5313 epigenomic features derived from deep learning model Enformer, mean_expression, and percentile). Percentile ranks the measured expression of each gene relative to the others. The features from Enformer are predicted locations of enhancers and promoters, which helps train the ctPred model by giving it more information to "learn" from. 

## ctPred

ctPred.py will generate the weights needed to generate the gene expression predictions. This will also produce a scatterplot that compares the observed genetic expression versus the predicted genetic expression of the model. If the data is of good quality, expect to see a positive linear association between observed and predicted expression. I got an average Spearman correlation of 0.80 for all 17 liver cell neural network models I generated. 

Below is an example of the scatterplot of the expression comparison of the periportal hepatoctye model I generated: 
<img width="2074" height="1638" alt="scPred_HG00096_periportal" src="https://github.com/user-attachments/assets/4b3f2f10-41a1-444d-b21a-53514811c1be" />

## l-ctPred

See [ATLAS liver pipeline](#atlas-liver-scpredixcan-pipeline) below: ctPred predictions in Geuvadis → PredictDb (Nextflow) → S-PrediXcan against UKB-PPP proteins.

## References

https://github.com/hakyimlab/scPrediXcan
  ctPred.py is based on Tutorial.ipynb from this repository. Also, the env.yml was sourced from this repository 
  
https://github.com/hakyimlab/scPrediXcan/blob/master/Scripts/Enformer_epigenomic_features/Geuvadis_individuals_epigenome.txt
  Links to the Zenodo databases with the epigenetic features derived from deep learning model Enformer. They come in the form of .h5 files.

---

# ATLAS liver scPrediXcan pipeline

Cell-type-specific gene expression models for the liver atlas (48 cell types),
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
                                  4. combine ► 5. cis/trans + FDR mapping ► 6. tile plots ► 7. cell-type comparison
```

Everything runs on this server (72 cores, ~470 GB RAM, shared). Long jobs go in
**tmux** or **nohup**, never only in a terminal or a Claude session.

---

## Folder layout

Paths are relative to `~/ATLAS` on the lab server. Only the scripts are in this repo, in the same layout (`NEXTFLOW/`, `exp_csv/`, `spredixcan/`); models, predictions and results stay on the server.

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

Nine representative cell types, one per lineage, went through stage 2 (PredictDb).
**Six were taken through stages 3–7** (approved handoff scope, Dec 2026);
CD8_T_Cell, B_Cell and Plasma_B_Cell have PredictDb models but no S-PrediXcan run:

| Lineage | Cell type (file name) |
|---|---|
| Hepatocyte | `Periportal_Hepatocyte` |
| Cholangiocyte | `Keratin` |
| Endothelial | `LSEC` |
| Mesenchymal | `CUX2__Hepatic_Stellate_Cell` |
| Myeloid | `Classical_Monocytes` |
| DC | `pDC` |
| T/NK | `CD8_T_Cell` (not run) |
| B | `B_Cell` (not run) |
| Plasma B | `Plasma_B_Cell` (not run) |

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

## Stage 0 — ctPred models 
The 48 `ctPred_model/scPred_<cell>.pt` models were trained outside this folder
and copied in. They were trained on a Mac (Nov 2026, in a local
`PlasmaXcan_data/` folder, Python `.venv`) with the three scripts at the top of
this repo, then copied to `~/ATLAS/ctPred_model/` on the server.

**Data (HLiCA, CZ CELLxGENE).** Four .h5ad datasets from the HLiCA collection
https://cellxgene.cziscience.com/collections/059202e1-1f1b-483f-9151-f3a25a380c39
(publication https://doi.org/10.64898/2026.06.30.735539). Cell types are the
`author_cell_type` labels. Every donor is labelled `disease = normal`, so all
donors count as controls.

| Local folder | CELLxGENE dataset (.h5ad download) | Cells | Models trained |
|---|---|---|---|
| `hlica/` | [HLiCA - human liver hepatocyte cells](https://datasets.cellxgene.cziscience.com/eb7c9548-e248-4dcf-ba1f-195531bde8c8.h5ad) | 228,368 | 7 (6 hepatocyte subtypes + Cycling) |
| `hlica_cho/` | [HLiCA - human liver cholangiocyte cells](https://datasets.cellxgene.cziscience.com/1d29777b-80c4-44ed-a6b2-e5431c074c34.h5ad) | 8,811 | 5 |
| `hlica_endo/` | [HLiCA - human liver endothelial cells](https://datasets.cellxgene.cziscience.com/ef880836-ca89-4258-8f86-1668c7415efa.h5ad) | 86,530 | 8 (7 endothelial + Cycling) |
| `hlica_all/` | [HLiCA - human liver all cells](https://datasets.cellxgene.cziscience.com/537e75ec-90e5-479d-84e9-d3f8793a3414.h5ad) | 524,699 | 30 (the cell types not covered by the three subsets above, + Cycling) |

That makes 50 models and 48 distinct cell types, because `Cycling` was trained
three times, once from each of three datasets. Also needed: `metadata.csv` and
`Gene_epigenomics_v0.csv` (see [Pre-processing Data](#pre-processing-data)).

**Steps, per dataset** (shown for the endothelial one):

```bash
# 1. pseudobulk: sum raw counts per cell type x donor -> pseudobulk_hlica_endo/pseudobulk_<cell>.tsv
python 01pseudobulk_h5ad.py \
    --h5ad hlica_endo/ef880836-ca89-4258-8f86-1668c7415efa.h5ad \
    --enformer-metadata enformer/metadata.csv \
    --outdir pseudobulk_hlica_endo/ \
    --celltype-col author_cell_type

# 2. training files: edit the 3 paths at the top of the script, then run it
#    epi        = enformer/Gene_epigenomics_v0.csv
#    pseudo_dir = pseudobulk_hlica_endo/
#    output_dir = ctPred_training_hlica_endo/   -> processed_IbG_pseudobulk_<cell>.csv
python 02make_ctPred_training_file.py

# 3. ctPred: one run per cell type. Set the input CSV, the model path
#    (ctPred_hlica_endo/ctPred_model/scPred_<cell>.pt) and the plot path
#    (ctPred_hlica_endo/png/scPred_<cell>.png) in ctPred/ctPred.py, then run it
python ctPred/ctPred.py > ctPred_hlica_endo/logs/<cell>.log 2>&1
```

`01pseudobulk_h5ad.py` repeats the steps of `01pseudobulk_sample.Rmd` directly on
the .h5ad. It keeps cells with more than 200 genes and genes detected in at least 3 cells, keeps genes
in the Enformer `metadata.csv`, and sums raw counts per donor (like Seurat v5
`AggregateExpression`). It reads the matrix in chunks, so the 524k-cell file
doesn't need to fit in memory. Each run writes `pseudobulk_summary.txt` (cells
and donors per cell type). `ctPred.py` uses the chromosome split written in the
script (train: most chromosomes; validation: chr7, 11, 14; test: chr5, 12, 20).
For step 3, a copy of `ctPred.py` with that cell type's paths filled in was made
for each run. Those copies were temporary and are not in the repo.

**Results.** Test-set Spearman correlation (observed vs predicted expression
percentile) is 0.76–0.88 across the 50 models, with a mean of 0.85. Per-model values are in
`figures/ctPred_scatter/test_set_correlations.tsv`, and every model's scatterplot is in
`figures/ctPred_scatter/<dataset>/` (see [Figures](#figures)). Example
(Periportal_Hepatocyte, Spearman 0.83):

<img src="figures/ctPred_scatter/hepatocyte/scPred_Periportal_Hepatocyte.png" alt="ctPred observed vs predicted expression on the test set, Periportal Hepatocyte" width="600">

> **Still open (Aliya):** which of the three `Cycling` models was copied to
> `~/ATLAS/ctPred_model/scPred_Cycling.pt`, and whether `~/ATLAS/pseudobulk/*.tsv`
> is the `pseudobulk_hlica_all/` output (48 cell types, matching the summary
> above).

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

## Stages 3–7 — S-PrediXcan, combine, mapping, plots, comparison

All in `spredixcan/`; full details, monitoring and resource tables are in
`spredixcan/README.md`. Paths and defaults are in `spredixcan/config.sh`
(models are read from `~/ATLAS/l-ctpred`, GWAS from `/home/claudia/ukbio/euro_amer`).

```bash
cd ~/ATLAS/spredixcan
bash 00setup_env.sh                                              # once

# 3. S-PrediXcan: every OID in oids.txt for one cell type (skips finished OIDs)
bash tmux_submit.sh spx_pDC run_cell.sh -j 5 pDC
bash missing_oid.sh pDC                                            # after it finishes
bash tmux_submit.sh spx_pDC_redo run_cell.sh -f oids_pDC_missing.txt pDC

# 4. combine + filter (p<0.05 and Bonferroni) -> filtered_output/
bash tmux_submit.sh combine_pDC combine.sh pDC

# 5. cis/trans annotation + per-cell-type q-values (GRCh38) -> mapping/
bash tmux_submit.sh mapping_pDC 03mapping.sh --cell_type pDC

# 6. tile plots -> plots/tile_<cell>.png (+ .tsv of plotted rows)
bash tmux_submit.sh plots_pDC 04tile_plot.sh --cell_type pDC

# 7. cell-type comparison across every mapped cell type -> compare/
bash tmux_submit.sh compare 05celltype_compare.sh

# or 4-7 in one go for newly finished cell types (combine runs in parallel)
bash tmux_submit.sh downstream downstream_cells.sh pDC Classical_Monocytes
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
- `04tile_plot.py --fdr-method bh_celltypes` (default, BH with the test count × 6 cell types; change `--n-cell-types` if cell types are added) or
  `--fdr-method qvalue` (the mapping q-values).
- `05celltype_compare.py`: shared vs strictly specific pairs, a calibrated z-difference
  test with effect-size classes and a `models_agree` flag, UpSet plot, specific-pairs tile
  plot, z-vs-z scatters and a trans-hotspot heatmap (`compare/`). Large or opposite
  differences mostly come from genes whose two models disagree, so filter on `models_agree`.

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
| `exp_csv/spearman_corr/positive_control/cis_positive_control.py` | `positive_control/cis_gene_z_by_celltype.csv` | does each protein's own (cis) gene give its strongest S-PrediXcan signal in the cell type that expresses it? (needs stage 3 output) |

Run with `~/anaconda3/envs/scPrediXcan/bin/python <script>`.

---

## Figures

All in `figures/`:

| File | What it shows |
|---|---|
| `ctPred_scatter/<dataset>/scPred_<cell>.png` | Stage 0: observed vs predicted expression percentile on the test chromosomes, one per ctPred model (50). `<dataset>` is `hepatocyte`, `cholangiocyte`, `endothelial` or `all_cells` (see the Stage 0 table) |
| `ctPred_scatter/test_set_correlations.tsv` | test-set Spearman and Pearson correlation and number of test genes for each of those 50 models (taken from the training logs) |
| `celltype_percentile_spearman_heatmap_all.png` (+ `celltype_percentile_spearman_all.csv`) | Spearman correlation of gene expression percentile (the `percentile` column of the ctPred training files) between all 48 HLiCA cell types, grouped by lineage |
| `celltype_percentile_spearman_lineage.png` (+ `celltype_percentile_spearman_lineage.csv`) | the same for one representative cell type per lineage |

The two heatmaps were made outside this repo, and the script that drew them is not included.

---

## Status as of December 2026

| Stage | Done | Not done |
|---|---|---|
| 1. Predictions | all 48 cell types | — |
| 2. PredictDb | 9 cell types + Cycling | 38 other cell types have predictions but no Nextflow run |
| 3. S-PrediXcan | 6 cell types: Periportal_Hepatocyte, Keratin, LSEC, CUX2__Hepatic_Stellate_Cell, Classical_Monocytes, pDC (2,895/2,895 each) | CD8_T_Cell, B_Cell, Plasma_B_Cell (out of scope) |
| 4–6. Combine, mapping, tile plots | the same 6 (last three finishing 2026-12-16) | — |
| 7. Cell-type comparison | the same 6 (finishing 2026-12-16) | S-MultiXcan (joint test across cell types) was planned but not done |

## Server notes

- **Check before launching:** `free -g`, `htop`, `tmux ls`. Other people use this machine.
- **Disk:** `/home` is a hard-drive RAID (slow random reads); `/` (incl. `/tmp`) is an SSD.
- **tmux:** detach is `Ctrl-b` then `d` (not together). If your terminal grabs `Ctrl-b`
  (VS Code does), detach from another shell: `tmux detach-client -s <session>`.
- After the 2026 overheating crash, some Python files in base anaconda were
  corrupted (pandas, statsmodels; reinstalled 2026-11-10). The `scPrediXcan`
  env and the model/input files checked out clean. If imports fail with
  `bad marshal data`, suspect corruption again.
