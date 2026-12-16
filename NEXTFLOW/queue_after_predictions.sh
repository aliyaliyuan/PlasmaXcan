#!/bin/bash
# Wait until predictions for the given cell types are complete AND the main queue
# has reached its last batch (Plasma_B_Cell), then run them through run_batches.sh.
cd /home/aliya/ATLAS/NEXTFLOW
cts=("$@")
for CT in "${cts[@]}"; do
  log=/home/aliya/ATLAS/exp_csv/${CT}_predictions.log
  until grep -q "Completed in" "$log" 2>/dev/null; do
    if ! pgrep -f "model_path ctPred_model/scPred_${CT}.pt" >/dev/null; then
      sleep 30; grep -q "Completed in" "$log" || { echo "$(date '+%F %T') prediction for $CT stopped without completing - see $log"; exit 1; }
    fi
    sleep 300
  done
  echo "$(date '+%F %T') predictions done: $CT"
done
until grep -q "=== batch: Plasma_B_Cell" batches.log; do sleep 300; done
echo "$(date '+%F %T') joining Plasma_B_Cell batch"
./run_batches.sh "${cts[@]}"
