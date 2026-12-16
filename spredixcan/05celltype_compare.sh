#!/bin/bash
# Wrapper so 05celltype_compare.py can be started with tmux_submit.sh.
# Usage: bash tmux_submit.sh compare 05celltype_compare.sh [--cell_type ...]
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
/home/aliya/anaconda3/bin/python3 -W ignore "$SCRIPT_DIR/05celltype_compare.py" "$@"
