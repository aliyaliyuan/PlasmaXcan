#!/bin/bash
# Run S-PrediXcan for a single OID / cell type.
# Usage: bash 00pwas_wrapper.sh --oid <OID> --cell <CELL> [--out_dir <OUT_DIR>]
# Exit status is non-zero if S-PrediXcan failed (so run_cell.sh can record it).

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

usage() {
    echo "Usage: $0 --oid <OID> --cell <CELL> [--out_dir <OUT_DIR>]"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --oid)     OID=$2; shift 2 ;;
        --cell)    CELL=$2; shift 2 ;;
        --out_dir) OUT_DIR=$2; shift 2 ;;
        -h|--help) usage ;;
        *) echo "unknown flag: $1"; usage ;;
    esac
done

if [[ -z "$OID" || -z "$CELL" ]]; then
    echo "ERROR: Missing required arguments"
    usage
fi
OUT_DIR="${OUT_DIR:-$OUT_BASE/${CELL}_cell}"
mkdir -p "$OUT_DIR" "$TMP_DIR"

activate_env || exit 1

output_file="${OUT_DIR}/ukb_${OID}_${CELL}_predixcan_output.csv"
if [ -f "$output_file" ]; then
    echo "WARNING: Output file $output_file already exists. Replacing..."
    rm -f "$output_file"
fi

echo "[$(date '+%F %T')] Running PWAS for $OID ($CELL) on $(hostname)"

python "$REPO/01run_predixcan.py" --oid "$OID" --cell "$CELL" --out_dir "$OUT_DIR"
status=$?

if [ $status -ne 0 ]; then
    echo "ERROR: S-PrediXcan failed for $OID (exit code $status)"
else
    echo "[$(date '+%F %T')] DONE: $output_file"
fi

conda deactivate
exit $status
