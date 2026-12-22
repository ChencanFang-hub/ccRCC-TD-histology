#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
mkdir -p results
python -IB reproduce/TableS1/analysis.py results
Rscript --vanilla reproduce/TableS2/analysis.R results
Rscript --vanilla reproduce/TableS3/analysis.R results
Rscript --vanilla reproduce/TableS4/analysis.R results
python -IB reproduce/TableS4/check.py
Rscript --vanilla reproduce/FigureS13/summarize.R results/S13G.tsv
python -IB reproduce/Figure6/check_splits.py
python -IB reproduce/Figure6/plot_transfer.py results
for script in reproduce/Figure*/panels.py; do
    echo "$script"
    python -IB "$script" results
done
