#!/bin/bash
# Shared settings for the S-PrediXcan (scPrediXcan) pipeline on this server.
# Every other script sources this file, so edit paths/resources here only.
# Any variable can also be overridden from the environment, e.g.
#   N_JOBS=20 bash run_cell.sh hepatocyte_interzonal

# ---- locations ---------------------------------------------------------------
# directory holding these scripts
export REPO="${REPO:-$HOME/ATLAS/spredixcan}"

# UKB-PPP European GWAS summary stats (read-only, owned by claudia)
export GWAS_DIR="${GWAS_DIR:-/home/claudia/ukbio/euro_amer}"

# single-cell PredictDB models (ATLAS l-ctPred, built by ~/ATLAS/NEXTFLOW/run_batches.sh):
export MODEL_DIR="${MODEL_DIR:-$HOME/ATLAS/l-ctpred}"   # <cell>/filtered_db/predict_db_Model_training_filtered.{db,txt.gz}

# MetaXcan checkout (system-wide copy on this server; 00setup_env.sh clones one if missing)
export METAXCAN_DIR="${METAXCAN_DIR:-/usr/local/bin/MetaXcan}"

# results
export OUT_BASE="${OUT_BASE:-$REPO/output}"                   # per-OID csv: $OUT_BASE/<cell>_cell/
export LOG_BASE="${LOG_BASE:-$REPO/logs}"                     # per-OID logs: $LOG_BASE/<cell>/
export FILTERED_DIR="${FILTERED_DIR:-$REPO/filtered_output}"  # 02format_output.R results
export TMP_DIR="${TMP_DIR:-$REPO/tmp}"                        # reformatted GWAS temp files

# default list of OIDs to run
export OID_FILE="${OID_FILE:-$REPO/oids.txt}"

# ---- software ----------------------------------------------------------------
export CONDA_BASE="${CONDA_BASE:-$HOME/anaconda3}"
export CONDA_ENV="${CONDA_ENV:-imlabtools}"   # numpy 1.23 + pandas 1.5 (MetaXcan needs them)
export RSCRIPT="${RSCRIPT:-/usr/bin/Rscript}"

# ---- resources ---------------------------------------------------------------
# This server: 72 cores, ~470 GB RAM, shared with other users.
# Measured (OID30771 x hepatocyte_interzonal): one S-PrediXcan job is
# single-threaded, takes ~27 min and peaks at ~19.3 GB RAM (same as the
# mem_free=19G used on ROCKS). RAM, not CPU, is the limit:
#   N_JOBS=16 -> ~310 GB peak, ~80 h for all 2896 OIDs of one cell type
#   N_JOBS=20 -> ~390 GB peak, ~64 h   (only if nobody else is using the box)
# Check `free -g` / `htop` before raising N_JOBS.
export N_JOBS="${N_JOBS:-16}"
export MEM_PER_JOB_GB="${MEM_PER_JOB_GB:-20}"
# GNU parallel waits to start a new job while free RAM < MEMFREE, and kills the
# newest job (it is retried later) if free RAM drops below MEMFREE/2.
export MEMFREE="${MEMFREE:-$(( MEM_PER_JOB_GB * 2 ))G}"

# keep numpy/BLAS single-threaded so N_JOBS ~= cores used
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# activate the conda env (call from scripts that need python/MetaXcan)
activate_env() {
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "ERROR: cannot activate conda env $CONDA_ENV" >&2; return 1; }
    export PYTHONNOUSERSITE=1
}
