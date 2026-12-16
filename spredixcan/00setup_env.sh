#!/bin/bash
# Replacement for 00install_predixcan.sh.
# This server already has anaconda3, a MetaXcan
# checkout, R, GNU parallel and tmux, so this script creates the imlabtools
# conda env (numpy 1.23 + pandas 1.5, required by MetaXcan) if needed and checks the rest.
# Usage: bash 00setup_env.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/config.sh"

ok()   { echo "  [ok]   $*"; }
bad()  { echo "  [MISSING] $*"; MISSING=1; }
MISSING=0

echo "Tools"
for t in tmux parallel "$RSCRIPT"; do
    command -v "$t" >/dev/null && ok "$t" || bad "$t (ask the server admin to install it)"
done

echo "Conda env: $CONDA_ENV"
source "$CONDA_BASE/etc/profile.d/conda.sh"
if ! conda env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
    echo "  creating $CONDA_ENV ..."
    # MetaXcan copy here uses numpy.object (gone in numpy 1.24) and drop(col, 1) (gone in pandas 2)
    conda create -n "$CONDA_ENV" -c conda-forge python=3.8 "numpy=1.23.5" "pandas=1.5.3" scipy=1.10.1 h5py -y
fi
activate_env || exit 1
python -c "import numpy, pandas, scipy, h5py; print('  [ok]   python', __import__('sys').version.split()[0], 'numpy', numpy.__version__, 'pandas', pandas.__version__, 'scipy', scipy.__version__)" \
    || bad "python packages: conda install -n $CONDA_ENV numpy pandas scipy h5py"

echo "MetaXcan: $METAXCAN_DIR"
if [[ ! -f "$METAXCAN_DIR/software/SPrediXcan.py" ]]; then
    echo "  not found -- cloning to $HOME/MetaXcan (set METAXCAN_DIR=\$HOME/MetaXcan in config.sh)"
    git clone https://github.com/hakyimlab/MetaXcan "$HOME/MetaXcan"
    METAXCAN_DIR="$HOME/MetaXcan"
fi
python "$METAXCAN_DIR/software/SPrediXcan.py" --help >/dev/null 2>&1 \
    && ok "SPrediXcan.py runs" || bad "SPrediXcan.py fails to start"
conda deactivate

echo "R packages"
"$RSCRIPT" -e 'for (p in c("data.table","dplyr","stringr","argparse","purrr","readr","fs","qvalue","RSQLite","biomaRt"))
  cat(if (requireNamespace(p, quietly=TRUE)) "  [ok]  " else "  [MISSING]", p, "\n")'
echo "  (biomaRt/qvalue are only needed for 03mapping.R: Rscript -e 'BiocManager::install(c(\"biomaRt\",\"qvalue\"))')"

echo "Data"
n_gwas=$(ls "$GWAS_DIR"/*.gz 2>/dev/null | wc -l)
[[ $n_gwas -gt 0 ]] && ok "$n_gwas GWAS files in $GWAS_DIR" || bad "no GWAS files in $GWAS_DIR"
cells=$(for d in "$MODEL_DIR"/*/filtered_db/predict_db_Model_training_filtered.db; do basename "$(dirname "$(dirname "$d")")"; done | tr '\n' ' ')
[[ -n "$cells" ]] && ok "models in $MODEL_DIR: $cells" || bad "no models in $MODEL_DIR"
[[ -f "$OID_FILE" ]] && ok "$(grep -c . "$OID_FILE") OIDs in $OID_FILE" || bad "$OID_FILE"

mkdir -p "$OUT_BASE" "$LOG_BASE" "$FILTERED_DIR" "$TMP_DIR"
echo
[[ $MISSING -eq 0 ]] && echo "Setup complete." || echo "Some items are missing (see above)."
