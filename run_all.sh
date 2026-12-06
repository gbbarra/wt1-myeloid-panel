#!/usr/bin/env bash
# Runs the whole analysis on the synthetic data (or on your own files with the same columns).
# Usage: bash run_all.sh [data_dir]   (default data/synthetic)
set -euo pipefail
DATA=${1:-data/synthetic}
if [ "$(basename "$DATA")" = "synthetic" ]; then
  echo "Running on synthetic data: the results show how the analysis works and do not reproduce the article."
fi
mkdir -p results
Rscript R/01_genorm.R "$DATA/counts.csv" results
Rscript R/02_deseq2_normalization.R "$DATA/counts.csv" results PUM1,PSMB2
python python/analysis.py --samples "$DATA/samples.csv" --variants "$DATA/variants.csv" \
  --expression results/normalized_expression.csv --counts "$DATA/counts.csv" --out results
