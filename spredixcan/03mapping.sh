#!/bin/bash
# Wrapper so 03mapping.R can be started with tmux_submit.sh.
# Usage: bash tmux_submit.sh mapping 03mapping.sh --cell_type Keratin LSEC Periportal_Hepatocyte
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"
"$RSCRIPT" "$REPO/03mapping.R" "$@"
