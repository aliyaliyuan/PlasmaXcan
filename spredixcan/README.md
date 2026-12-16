# scPrediXcan (S-PrediXcan) on this server, using tmux + GNU parallel

Port of `~/ATLAS/sc_predixcan_on_rocks` (SGE/qsub on the ROCKS cluster) to this
single 72-core / ~470 GB machine. Jobs that were a qsub array (`-t 1-2896 -tc 50`)
now run as a GNU `parallel` pool (`N_JOBS` at a time) inside a detached tmux
session.

## Files
| new script | replaces (ROCKS) | what it does |
|---|---|---|
| `config.sh` | hard-coded paths in each script | **all paths and resources in one place**; every script sources it |
| `00setup_env.sh` | `00install_predixcan.sh` | creates the `imlabtools` conda env (numpy 1.23, pandas 1.5) if missing and checks tools, MetaXcan, R pkgs, data |
| `00pwas_wrapper.sh` | `00pwas_wrapper.sh` | runs one OID × cell; exits non-zero on failure |
| `01run_predixcan.py` | `01run_predixcan.py` | reformats the GWAS file and calls `SPrediXcan.py` |
| `run_cell.sh` | `rocks_cluster_jobs*.sh` | runs all OIDs for one/several/all cell types in parallel, skipping ones already done |
| `tmux_submit.sh` | `qsub` | launches any script in a detached tmux session and logs it |
| `combine.sh` + `02format_output.R` | `rocks_combine.sh` + `02format_output.R` | merge and filter (p<0.05, Bonferroni) per cell type |
| `missing_oid.sh` + `missing_oid_outputs.R` | `rocks_missing_oid.sh` + `missing_oid_outputs.R` | write `oids_<cell>_missing.txt` for re-runs |
| `03mapping.R` | `03mapping.R` | cis/trans annotation and FDR (q-values per cell type) |
| `oids.txt` | `oids.txt` | 2896 UKB-PPP OIDs |

## Inputs on this server (set in `config.sh`)
- GWAS: `/home/claudia/ukbio/euro_amer/*_<OID>_*.gz` (read-only, so the temp reformatted GWAS goes to `tmp/`)
- Models: `~/ATLAS/l-ctpred/<cell>/filtered_db/predict_db_Model_training_filtered.{db,txt.gz}` (9 ATLAS cell types, built by `~/ATLAS/NEXTFLOW/run_batches.sh`)
- MetaXcan: `/usr/local/bin/MetaXcan`
- Conda env: `imlabtools` in `~/anaconda3` (python 3.8, numpy 1.23.5, pandas 1.5.3; this MetaXcan copy breaks on numpy>=1.24 and pandas>=2)

## Quick start
```bash
cd ~/ATLAS/spredixcan
bash 00setup_env.sh                                       # once

bash tmux_submit.sh hep_inter run_cell.sh hepatocyte_interzonal      # one cell type
bash tmux_submit.sh cd4       run_cell.sh -j 16 cd4_t                # fewer parallel jobs
bash tmux_submit.sh all_cells run_cell.sh all                        # all 9 cell types, one after another

bash missing_oid.sh hepatocyte_interzonal                 # after it finishes
bash tmux_submit.sh hep_redo run_cell.sh -f oids_hepatocyte_interzonal_missing.txt hepatocyte_interzonal

bash combine.sh hepatocyte_interzonal                     # -> filtered_output/
Rscript 03mapping.R --cell_type all                       # -> mapping/ (biomaRt on first run, then cached)
```
`run_cell.sh` skips OIDs that already have a non-empty output csv, so you can
simply re-run the same command after a crash or a kill. Use `--force` to redo everything.

## Monitoring (qsub/qstat/qdel equivalents)
| ROCKS | here |
|---|---|
| `qsub script.sh` | `bash tmux_submit.sh <name> <script> [args]` |
| `qstat` | `tmux ls`; `htop -u $USER` |
| watch a job | `tmux attach -t <name>` (detach: `Ctrl-b` then `d`) or `tail -f logs/tmux_<name>.log` |
| `qdel` | `tmux kill-session -t <name>`, then `pkill -f "run_cell.sh"` if any job processes remain |
| `qstat -j <id> \| grep error` | `cat logs/<cell>/failed_oids.txt`; `grep ERROR logs/<cell>/*.out` |

Logs per cell type in `logs/<cell>/`: `<OID>_<cell>.out` (one per job, same naming as
the SGE logs), `joblog.tsv` (GNU parallel exit codes and runtimes), `failed_oids.txt`.

## Resources
Measured on this server (OID30771, hepatocyte_interzonal): one job is single-threaded and takes
**~27 min** with a **~19.3 GB** RAM peak, the same 19G that ROCKS requested. RAM is the limit here, not CPU.

| `N_JOBS` | peak RAM | time for one cell type (2896 OIDs) |
|---|---|---|
| 16 (default) | ~310 GB | ~80 h |
| 20 | ~390 GB | ~64 h (only if the machine is otherwise idle) |

- The machine is shared, so check `free -g` / `htop` before a big run.
- `parallel --memfree` (`MEMFREE`, default 40G) holds back new jobs when RAM is low. If free RAM
  falls below half of that, it kills the newest job and retries it later.
- Override for one run with `N_JOBS=12 bash tmux_submit.sh ...` or `run_cell.sh -j 12 ...`.
- `run_cell.sh all` runs cell types one after another. 9 cells at 16 jobs is roughly 4–5 weeks,
  so start with the cell types you need first.

## Changes from the ROCKS version (If using MONGODB)
- All paths come from `config.sh`, not `/home/ckrueger2/...`.
- The temp GWAS file is written to `tmp/` (the GWAS folder is read-only) and is always removed.
- The wrapper returns S-PrediXcan's exit code, so failures show up in `joblog.tsv`.
- `02format_output.R` adds an `olink_id` column so merged rows show which protein they came from.
- `missing_oid_outputs.R` compares `oids.txt` to the outputs by default (`--mode logs` gives the old log-based check).
- `03mapping.R` reads the gene lists straight from the model `.db` files, so the sqlite3/scp step is gone. Outputs go to `mapping/`, and NA p-values are skipped before `qvalue()`.
- Since 2026-12-02, `03mapping.R` computes q-values per cell type (not pooled), decides cis-same by Ensembl ID, handles proteins with several coding genes without duplicating rows, and caches the biomaRt table in `mapping/mapped_genes_GRCh38.txt`, and uses GRCh38 gene coordinates to match the Olink map (the original queried GRCh37). Run it with `bash tmux_submit.sh <name> 03mapping.sh --cell_type ...`. The original is kept as `03mapping_v1_pooledFDR.R`.

- `05celltype_compare.py` (2026-12-10) compares cell types: strict specificity, a calibrated z-difference test (null rho estimated per gene from z across proteins), UpSet, specific-pairs tile plot, z-vs-z scatters and a trans-hotspot heatmap -> `compare/`. Run: `bash tmux_submit.sh compare 05celltype_compare.sh` (all mapped cell types). Opposite/large differences mostly come from genes whose models disagree; filter on `models_agree` in `diff_tests.tsv`.
- `downstream_cells.sh CELL ...` runs combine (one process per cell, in parallel), 03mapping, tile plots for all mapped cells and 05celltype_compare in one go: `bash tmux_submit.sh downstream downstream_cells.sh CELL [CELL ...]`.

## Progress as of Dec 2026
Six cell types were analysed: Keratin, LSEC, Periportal_Hepatocyte, CUX2__Hepatic_Stellate_Cell, Classical_Monocytes, pDC. CD8_T_Cell, B_Cell and Plasma_B_Cell have models but were not run (approved scope). Significance for tile plots and comparisons is BH with the test count multiplied by the number of cell types (`--n-cell-types`, default 6); if more cell types are added, pass the new count and rerun 04/05. S-MultiXcan across cell types was planned but not done.

## Copy results elsewhere
```bash
scp -r ~/ATLAS/spredixcan/filtered_output/ user@host:/path/
```
