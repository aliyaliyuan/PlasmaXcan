#!/bin/bash
# Replacement for rocks_combine.sh: merge/filter all outputs for a cell type.
# Usage: bash combine.sh <cell_type> [<cell_type> ...]    (or: all)
#   e.g. bash combine.sh hepatocyte_interzonal
#        bash tmux_submit.sh combine_all combine.sh all

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

[[ $# -ge 1 ]] || { sed -n '2,5p' "$0"; exit 1; }
CELLS=("$@")
if [[ "$1" == "all" ]]; then
    mapfile -t CELLS < <(for d in "$OUT_BASE"/*_cell; do b=$(basename "$d"); echo "${b%_cell}"; done)
fi

for CELL in "${CELLS[@]}"; do
    echo "===== $CELL ====="
    "$RSCRIPT" "$REPO/02format_output.R" --cell_type "$CELL"
done
