#!/bin/bash
# Graceful restart of running S-PrediXcan cell types with fewer jobs.
# Usage: bash relaunch_fewer_jobs.sh <N_JOBS> <CELL>:<PARALLEL_PID> [...]
# Waits for each (already SIGHUP'ed) GNU parallel to drain, then restarts that
# cell type in a fresh tmux session; finished OIDs are skipped by run_cell.sh.
cd "$(dirname "$0")"
NJ=$1; shift
for pair in "$@"; do
  (
    cell=${pair%%:*}; pid=${pair##*:}
    while kill -0 "$pid" 2>/dev/null; do sleep 30; done
    sleep 20   # let run_cell.sh write its summary
    echo "[$(date '+%F %T')] $cell drained; restarting with -j $NJ"
    tmux kill-session -t "spx_$cell" 2>/dev/null
    bash tmux_submit.sh "spx_$cell" run_cell.sh -j "$NJ" "$cell"
  ) &
done
wait
echo "[$(date '+%F %T')] all relaunched"
