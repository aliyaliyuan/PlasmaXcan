#!/bin/bash
# Run PredictDb Nextflow on ATLAS ctPred predictions, BATCH cell types at a time.
# Usage: ./run_batches.sh <CellType> [CellType ...]
# Results -> /home/aliya/ATLAS/l-ctpred/<CellType>; each run launches from its own
# folder (NEXTFLOW/runs/<CellType>) so work/ dirs and run histories stay separate.
# Cell types whose filtered .db already exists are skipped.
BATCH=3
export JAVA_HOME=/home/aliya/java17/jdk-17.0.12
export JAVA_CMD=$JAVA_HOME/bin/java
export NXF_VER=25.04.0
export PATH=$JAVA_HOME/bin:$PATH
OUT=/home/aliya/ATLAS/l-ctpred
RUNS=/home/aliya/ATLAS/NEXTFLOW/runs

run_one() {
  local CT=$1
  if ls $OUT/$CT/filtered_db/*.db >/dev/null 2>&1; then echo "$(date '+%F %T') skip $CT (already done)"; return; fi
  mkdir -p $RUNS/$CT && cd $RUNS/$CT
  echo "$(date '+%F %T') start $CT"
  nextflow -q run /home/aliya/PredictDb-nextflow/main.nf -ansi-log false \
    --gene_annotation /home/aliya/Liver/NEXTFLOW/gencode.v49.annotation.gtf \
    --snp_annotation /home/aliya/Liver/NEXTFLOW/all_chrs.snp_annot_v1.txt \
    --genotype /home/aliya/Liver/NEXTFLOW/all_chrs.geno_v1.txt \
    --gene_exp /home/aliya/ATLAS/exp_csv/${CT}_predictions.csv \
    --outdir $OUT/$CT \
    --nfolds 3 \
    --max_cpus 40 \
    > $RUNS/$CT/nextflow_console.log 2>&1
  echo "$(date '+%F %T') finished $CT (exit $?)"
}

cts=("$@")
for ((i=0; i<${#cts[@]}; i+=BATCH)); do
  echo "$(date '+%F %T') === batch: ${cts[@]:i:BATCH}"
  for CT in "${cts[@]:i:BATCH}"; do
    [ -f /home/aliya/ATLAS/exp_csv/${CT}_predictions.csv ] || { echo "missing CSV for $CT"; continue; }
    run_one $CT &
  done
  wait
done
echo "$(date '+%F %T') all batches done"
