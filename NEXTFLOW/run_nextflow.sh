#!/bin/bash
# Usage: ./run_nextflow.sh <CellType>   (expects /home/aliya/ATLAS/exp_csv/<CellType>_predictions.csv)
set -e
CT=${1:?cell type required}
export JAVA_HOME=/home/aliya/java17/jdk-17.0.12
export JAVA_CMD=$JAVA_HOME/bin/java
export NXF_VER=25.04.0
export PATH=$JAVA_HOME/bin:$PATH
cd /home/aliya/ATLAS/NEXTFLOW

nextflow run /home/aliya/PredictDb-nextflow/main.nf \
  --gene_annotation /home/aliya/Liver/NEXTFLOW/gencode.v49.annotation.gtf \
  --snp_annotation /home/aliya/Liver/NEXTFLOW/all_chrs.snp_annot_v1.txt \
  --genotype /home/aliya/Liver/NEXTFLOW/all_chrs.geno_v1.txt \
  --gene_exp /home/aliya/ATLAS/exp_csv/${CT}_predictions.csv \
  --outdir /home/aliya/ATLAS/NEXTFLOW/${CT} \
  --nfolds 3 \
  --max_cpus 40 \
  2>&1 | tee /home/aliya/ATLAS/NEXTFLOW/${CT}_nextflow.log
