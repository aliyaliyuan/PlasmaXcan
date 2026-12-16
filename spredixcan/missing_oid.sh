#!/bin/bash
# Replacement for rocks_missing_oid.sh: list OIDs without output for a cell type.
# Usage: bash missing_oid.sh <cell_type> [--mode list|logs]
# Writes oids_<cell_type>_missing.txt; re-run those with
#   bash tmux_submit.sh <name> run_cell.sh -f oids_<cell_type>_missing.txt <cell_type>

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

[[ $# -ge 1 ]] || { sed -n '2,5p' "$0"; exit 1; }
CELL=$1; shift
"$RSCRIPT" "$REPO/missing_oid_outputs.R" --cell_type "$CELL" "$@"
