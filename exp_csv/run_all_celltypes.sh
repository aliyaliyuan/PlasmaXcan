#!/bin/bash
# Run ctPred predictions for every cell type model in parallel, skipping ones already done.
cd /home/aliya/ATLAS
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
for m in ctPred_model/scPred_*.pt; do
  ct=$(basename "$m" .pt); ct=${ct#scPred_}
  out=exp_csv/${ct}_predictions.csv
  if [ -e "$out" ]; then echo "skip $ct"; continue; fi
  echo "start $ct"
  nohup /home/aliya/anaconda3/envs/scPrediXcan/bin/python /home/aliya/scPrediXcan/Scripts/ctPred/predict_h5.py \
    --model_path "$m" \
    --input_folder /home/aliya/Liver/Geuvadis \
    --ref_csv /home/aliya/Liver/NEXTFLOW/coding_gene_biomart_TSS_dictionary.csv \
    --output_path "$out" \
    > exp_csv/${ct}_predictions.log 2>&1 &
done
