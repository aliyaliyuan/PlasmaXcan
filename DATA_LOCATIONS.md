# Data locations on the lab server

Where every data file for the ATLAS liver scPrediXcan project lives, as of the
December 2026 handoff. Scripts are not listed here; they are in the GitHub repo
(https://github.com/aliyaliyuan/PlasmaXcan) and in the same folders on the server.
Sizes are as of 2026-12-16.

> **Disk warning (2026-12-16):** `/home` (a hard-drive RAID, `/dev/sda`) returned
> Input/output errors on 4 S-PrediXcan result files. They were re-run, and the
> unreadable copies were kept in `spredixcan/output/_unreadable_disk_error/`.
> Copy anything important off this disk.

Paths starting with `~/` mean `/home/aliya/`.

---

## 1. Inputs (made by others, or downloaded)

| What | Path | Size | Notes |
|---|---|---|---|
| UKB-PPP protein GWAS (European) | `/home/claudia/ukbio/euro_amer/` | 1.1 TB | `<GENE>_<UniProt>_<OID>_v1_<panel>_combined.gz`; GRCh37. Owned by Claudia (read only) |
| Olink protein map | `/home/claudia/ukbio/olink_protein_map_3k_v1.tsv` | 472 KB | OID → gene, UniProt, GRCh38 coordinates |
| Geuvadis Enformer epigenomes | `~/Liver/Geuvadis/` | 698 GB | 448 per-individual `.h5` files (19,563 genes × 4 × 5,313) |
| Geuvadis genotypes | `~/Liver/NEXTFLOW/all_chrs.geno_v1.txt` | 22 GB | PredictDb input |
| Geuvadis SNP annotation | `~/Liver/NEXTFLOW/all_chrs.snp_annot_v1.txt` | 278 MB | PredictDb input |
| GENCODE v49 annotation | `~/Liver/NEXTFLOW/gencode.v49.annotation.gtf` | 3.1 GB | PredictDb input |
| Gene TSS dictionary | `~/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv` | 1.4 MB | `--ref_csv` for stage 1 predictions |
| Enformer metadata | `~/Liver/metadata.csv` | 1.4 MB | from https://zenodo.org/records/15477910 |
| Enformer gene epigenomic features | `~/Liver/1111/Gene_epigenomics_v0.csv` | 981 MB | ctPred training features |
| HLiCA atlas (hepatocytes) | `~/ATLAS/hlica_eb7c9548.h5ad` | 2.2 GB | the other three HLiCA `.h5ad` files (cholangiocyte, endothelial, all cells) are only on the Mac used for stage 0 |
| Original liver Seurat object | `~/Zenodo/processed_seurat_object/MASLD_snRNA_seq_seurat_v4.rds` | 2.3 GB | data for the first (non-ATLAS) liver models, https://zenodo.org/records/14586466 |

## 2. Stage 0: ctPred models (trained on a Mac, copied in)

| What | Path | Size |
|---|---|---|
| 48 trained ctPred models | `~/ATLAS/ctPred_model/scPred_<cell>.pt` | 64 MB |
| Observed pseudobulk per cell type | `~/ATLAS/pseudobulk/pseudobulk_<cell>.tsv` (48) | 269 MB |
| Example ctPred training input | `~/ATLAS/IbG/processed_IbG_pseudobulk_Activated_Monocytes.csv` | 328 MB |

## 3. Stage 1: predicted expression in Geuvadis

| What | Path | Size |
|---|---|---|
| Predictions, 48 cell types | `~/ATLAS/exp_csv/<cell>_predictions.csv` (19,563 genes × 448 people; `.log` next to each) | 7.4 GB |
| QC analysis tables | `~/ATLAS/exp_csv/spearman_corr/*.csv`, `per_gene_pairwise_rho_nextflow.csv.gz` | 48 MB |
| cis positive control | `~/ATLAS/exp_csv/spearman_corr/positive_control/cis_gene_z_by_celltype.csv` | 100 KB |

## 4. Stage 2: PredictDb models (Nextflow)

| What | Path | Size |
|---|---|---|
| **Final models, 9 cell types** | `~/ATLAS/l-ctpred/<cell>/filtered_db/predict_db_Model_training_filtered.db` (weights) and `.txt.gz` (covariances) | 13 GB |
| Nextflow run reports | `~/ATLAS/l-ctpred/<cell>/pipeline_info/` | — |
| Cycling test run | `~/ATLAS/NEXTFLOW/Cycling/filtered_db/` | 1.5 GB |
| Per-run Nextflow logs | `~/ATLAS/NEXTFLOW/runs/<cell>/` (`work/` folders deleted) | 4 MB |
| rho_avg tables | `~/ATLAS/NEXTFLOW/ANALYSIS/rho_avg_by_gene.csv`, `rho_avg_summary.csv` | 17 MB |

The 9 cell types: Periportal_Hepatocyte, Keratin, LSEC, CUX2__Hepatic_Stellate_Cell,
Classical_Monocytes, pDC, CD8_T_Cell, B_Cell, Plasma_B_Cell.

## 5. Stages 3–7: S-PrediXcan and downstream (6 cell types)

All under `~/ATLAS/spredixcan/`. Cell types: Periportal_Hepatocyte, Keratin, LSEC,
CUX2__Hepatic_Stellate_Cell, Classical_Monocytes, pDC.

| Stage | What | Path | Size |
|---|---|---|---|
| 3 | Raw S-PrediXcan results, one CSV per protein (2,895 per cell type) | `output/<cell>_cell/ukb_<OID>_<cell>_predixcan_output.csv` | 47 GB (7.8 GB per cell type) |
| 3 | OID list | `oids.txt` (2,896 lines; OID21327 listed twice) | 26 KB |
| 3 | Per-OID logs, GNU parallel job logs | `logs/<cell>/` | 1.3 GB (with all logs) |
| 4 | All gene–protein pairs with p < 0.05 | `filtered_output/merged_significant_results_p05_<cell>.tsv` | ~550 MB each |
| 4 | Bonferroni-significant pairs | `filtered_output/merged_significant_results_bcorr_<cell>.tsv` | ~9 MB each |
| 4 | Bonferroni thresholds | `filtered_output/bonferroni_thresholds_<cell>.txt` | — |
| 5 | **Every test, annotated** (cis/trans, distance, q-value) | `mapping/annotated/sc_predixcan_results_annotated_<cell>.txt.gz` | ~2.8 GB each |
| 5 | Per-cell-type q < 0.05 rows | `mapping/fdr/sc_predixcan_results_fdr_<cell>.txt` | — |
| 5 | All cell types' q < 0.05 rows stacked | `mapping/sc_predixcan_results_fdr.txt` | 76 MB |
| 5 | Gene coordinates (biomaRt GRCh38 cache) | `mapping/mapped_genes_GRCh38.txt` | 1.7 MB |
| 5 | Protein coordinates, gene lists per model | `mapping/mapped_proteins.txt`, `mapping/all_genes_unique.txt`, `mapping/gene_lists/<cell>_genes.txt` | — |
| 6 | Tile plots and plotted rows | `plots/tile_<cell>.png`, `plots/tile_<cell>.tsv` | 95 MB |
| 7 | Wide table: z, p, significance per cell type | `compare/pairs_by_celltype.tsv` | 33 MB |
| 7 | Pairwise difference tests (with `models_agree`) | `compare/diff_tests.tsv` | 278 MB |
| 7 | Gene model similarity between cell types | `compare/gene_similarity.tsv` | 23 MB |
| 7 | Trans hotspots, summary, figures | `compare/hotspots.tsv`, `compare/summary.txt`, `compare/*.png` | — |
| — | Unreadable copies of 4 re-run results (disk errors) | `output/_unreadable_disk_error/` | — |

## 6. Figures

Server copies (the repo has all of them under `figures/`):

| What | Path |
|---|---|
| Tile plots | `~/ATLAS/spredixcan/plots/tile_<cell>.png` |
| Cell-type comparison | `~/ATLAS/spredixcan/compare/*.png` |
| Cell-type similarity, predicted vs pseudobulk | `~/ATLAS/exp_csv/spearman_corr/*.png`, `*.pdf` |
| PredictDb rho_avg | `~/ATLAS/NEXTFLOW/ANALYSIS/rho_avg_density.png` |
| Nextflow pipeline graph and reports | `~/ATLAS/l-ctpred/<cell>/pipeline_info/` |
