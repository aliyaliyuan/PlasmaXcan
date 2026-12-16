#!/bin/bash
# Wrapper so 04tile_plot.py can be started with tmux_submit.sh.
# Usage: bash tmux_submit.sh plots 04tile_plot.sh --cell_type Keratin LSEC Periportal_Hepatocyte
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
/home/aliya/anaconda3/bin/python3 -W ignore "$SCRIPT_DIR/04tile_plot.py" "$@"
