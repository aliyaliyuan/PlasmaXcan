#!/bin/bash
# Start any pipeline step in a detached tmux session (the "qsub" of this server).
# The session stays open after the command ends so you can read the output,
# and everything printed is also saved to $LOG_BASE/tmux_<session>.log.
#
# Usage: bash tmux_submit.sh <session_name> <script> [args...]
#
# Examples:
#   bash tmux_submit.sh hep_inter  run_cell.sh hepatocyte_interzonal
#   bash tmux_submit.sh hep_peri   run_cell.sh -j 16 -f oids_hepatocyte_periportal_missing.txt hepatocyte_periportal
#   bash tmux_submit.sh all_cells  run_cell.sh all
#   bash tmux_submit.sh combine_b  combine.sh b
#
# Then:
#   tmux ls                      list sessions          (~ qstat)
#   tmux attach -t hep_inter     watch it; detach with Ctrl-b then d
#   tmux kill-session -t hep_inter                      (~ qdel; also run: pkill -f "cell hepatocyte_interzonal")
#   tail -f logs/tmux_hep_inter.log

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

if [[ $# -lt 2 ]]; then
    sed -n '2,21p' "$0"; exit 1
fi

SESSION=$1; shift
SCRIPT=$1; shift
[[ -f "$SCRIPT" ]] || SCRIPT="$REPO/$SCRIPT"
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT"; exit 1; }

if tmux has-session -t "$SESSION" 2>/dev/null; then
    echo "ERROR: tmux session '$SESSION' already exists (tmux attach -t $SESSION, or pick another name)"
    exit 1
fi

mkdir -p "$LOG_BASE"
LOG="$LOG_BASE/tmux_${SESSION}.log"

# quote the arguments safely for the tmux command string
CMD="bash $(printf '%q' "$SCRIPT")"
for a in "$@"; do CMD+=" $(printf '%q' "$a")"; done

# A tmux server keeps its own environment, so forward the pipeline settings
# explicitly (lets you do e.g. `N_JOBS=12 bash tmux_submit.sh ...`).
ENV_ARGS=()
for v in REPO GWAS_DIR MODEL_DIR METAXCAN_DIR OUT_BASE LOG_BASE FILTERED_DIR TMP_DIR OID_FILE \
         CONDA_BASE CONDA_ENV RSCRIPT N_JOBS MEM_PER_JOB_GB MEMFREE; do
    ENV_ARGS+=(-e "$v=${!v}")
done

tmux new-session -d -s "$SESSION" -c "$REPO" "${ENV_ARGS[@]}" \
    "echo \"[\$(date '+%F %T')] START: $CMD\"; $CMD 2>&1 | tee -a $(printf '%q' "$LOG"); \
     echo \"[\$(date '+%F %T')] FINISHED (exit \${PIPESTATUS[0]}). Press Enter to close.\"; read"

echo "Started tmux session '$SESSION': $CMD"
echo "  attach : tmux attach -t $SESSION   (detach: Ctrl-b d)"
echo "  log    : $LOG"
