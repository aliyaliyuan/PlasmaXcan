#!/bin/bash
# Replacement for rocks_cluster_jobs.sh (the qsub array job).
# Runs every OID in an OID list for one or more cell types, N_JOBS at a time,
# using GNU parallel on this machine. Normally started inside tmux by
# tmux_run_cell.sh, but it can be run directly too.
#
# Usage: bash run_cell.sh [-f OID_FILE] [-j N_JOBS] [--force] CELL [CELL ...]
#        bash run_cell.sh all            # every cell type in $MODEL_DIR
#
#   -f OID_FILE   list of OIDs, one per line (default: $OID_FILE = oids.txt)
#   -j N_JOBS     concurrent jobs (default: $N_JOBS from config.sh)
#   --force       re-run OIDs that already have an output csv
#
# Logs:   $LOG_BASE/<cell>/<OID>_<cell>.out       (one per OID, like the SGE logs)
#         $LOG_BASE/<cell>/joblog.tsv            (GNU parallel job log: exit codes, runtimes)
#         $LOG_BASE/<cell>/failed_oids.txt       (OIDs whose job exited non-zero)

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

FORCE=0
CELLS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -f) OID_FILE=$2; shift 2 ;;
        -j) N_JOBS=$2; shift 2 ;;
        --force) FORCE=1; shift ;;
        -h|--help) sed -n '2,17p' "$0"; exit 0 ;;
        *) CELLS+=("$1"); shift ;;
    esac
done

if [[ ${#CELLS[@]} -eq 0 ]]; then
    echo "ERROR: give at least one cell type (or 'all')"; sed -n '2,17p' "$0"; exit 1
fi
if [[ "${CELLS[0]}" == "all" ]]; then
    mapfile -t CELLS < <(for d in "$MODEL_DIR"/*/filtered_db/predict_db_Model_training_filtered.db; do
        basename "$(dirname "$(dirname "$d")")"; done)
fi
[[ -f "$OID_FILE" ]] || { echo "ERROR: OID file not found: $OID_FILE"; exit 1; }
command -v parallel >/dev/null || { echo "ERROR: GNU parallel not installed"; exit 1; }

echo "OID file : $OID_FILE ($(grep -c . "$OID_FILE") OIDs)"
echo "Cells    : ${CELLS[*]}"
echo "Jobs     : $N_JOBS concurrent (will not start new jobs if free RAM < $MEMFREE)"
echo

for CELL in "${CELLS[@]}"; do
    if [[ ! -f "$MODEL_DIR/$CELL/filtered_db/predict_db_Model_training_filtered.db" ]]; then
        echo "ERROR: no model for '$CELL' in $MODEL_DIR -- skipping"; continue
    fi

    OUT_DIR="$OUT_BASE/${CELL}_cell"
    LOG_DIR="$LOG_BASE/${CELL}"
    mkdir -p "$OUT_DIR" "$LOG_DIR" "$TMP_DIR"

    # build the to-do list (skip OIDs already finished unless --force)
    TODO="$LOG_DIR/todo_oids.txt"
    if [[ $FORCE -eq 1 ]]; then
        awk 'NF && !seen[$1]++ {print $1}' "$OID_FILE" > "$TODO"
    else
        while read -r OID; do
            [[ -z "$OID" ]] && continue
            [[ -s "$OUT_DIR/ukb_${OID}_${CELL}_predixcan_output.csv" ]] || echo "$OID"
        done < <(awk 'NF && !seen[$1]++ {print $1}' "$OID_FILE") > "$TODO"
    fi
    n_todo=$(grep -c . "$TODO")
    echo "[$(date '+%F %T')] $CELL: $n_todo OIDs to run -> $OUT_DIR"
    [[ $n_todo -eq 0 ]] && continue

    # one log per OID, mirroring the SGE "<OID>_<cell>.out" naming
    parallel --jobs "$N_JOBS" --memfree "$MEMFREE" --delay 0.5 \
             --joblog "$LOG_DIR/joblog.tsv" --bar \
             "bash '$REPO/00pwas_wrapper.sh' --oid {} --cell '$CELL' --out_dir '$OUT_DIR' > '$LOG_DIR/{}_${CELL}.out' 2>&1" \
             :::: "$TODO"

    # summarise failures from the job log (column 7 = exit value, last column = command)
    awk -F'\t' 'NR>1 && $7!=0 {match($9, /--oid [^ ]+/); print substr($9, RSTART+6, RLENGTH-6)}' \
        "$LOG_DIR/joblog.tsv" | sort -u > "$LOG_DIR/failed_oids.txt"
    n_out=$(ls "$OUT_DIR"/*_predixcan_output.csv 2>/dev/null | wc -l)
    echo "[$(date '+%F %T')] $CELL finished: $n_out output files, $(grep -c . "$LOG_DIR/failed_oids.txt") failed (see $LOG_DIR/failed_oids.txt)"
    echo
done
