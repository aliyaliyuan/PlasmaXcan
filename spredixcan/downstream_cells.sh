#!/bin/bash
# Run combine (one process per cell type, in parallel) -> 03mapping -> 04 tile plots
# for the given cell types, then redraw tile plots for every mapped cell type
# and run 05celltype_compare across all of them.
# Usage: bash tmux_submit.sh downstream downstream_cells.sh CELL [CELL ...]
set -e
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
echo "[$(date '+%F %T')] combine (parallel): $*"
pids=()
for c in "$@"; do bash combine.sh "$c" > "logs/combine_$c.log" 2>&1 & pids+=($!); done
for p in "${pids[@]}"; do wait "$p"; done
echo "[$(date '+%F %T')] mapping: $*";          bash 03mapping.sh --cell_type "$@"
echo "[$(date '+%F %T')] tile plots: all";      bash 04tile_plot.sh --cell_type all
echo "[$(date '+%F %T')] compare: all";         bash 05celltype_compare.sh --cell_type all
echo "[$(date '+%F %T')] downstream done"
