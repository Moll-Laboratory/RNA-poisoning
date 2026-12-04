#!/usr/bin/env bash
# Build the three manuscript figures from the caches made by code/, code_LPS/ and
# code_GSE136831/ (scripts 01-04b of each folder must have been run first).
#   BASE_DIR=/path/to/project bash code_figures/run_all.sh
# Outputs go to $V2_DIR (default $BASE_DIR/test-figures-v2).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export BASE_DIR="${BASE_DIR:-F:/solo-project-rna-contamination}"
export V2_DIR="${V2_DIR:-$BASE_DIR/test-figures-v2}"
RSCRIPT="${RSCRIPT:-Rscript}"
mkdir -p "$V2_DIR/logs"
# GSEA runs (~25 min), skipped if they exist
[ -f "$V2_DIR/data/gsea_Human.rds" ] || "$RSCRIPT" "$HERE/00_gsea_all_datasets.R" > "$V2_DIR/logs/00_gsea.log" 2>&1
for ds in BLM Human LPS; do   # Fig 1, Fig 2, Supp Fig 1
  # contamination module score (loads one Seurat object), skipped if it exists
  [ -f "$V2_DIR/data/contam_score_${ds}_top50.rds" ] || DS=$ds TOP=50 "$RSCRIPT" "$HERE/03_contamination_score.R" > "$V2_DIR/logs/03_$ds.log" 2>&1
  echo "== $ds"
  DS=$ds "$RSCRIPT" "$HERE/01_build_figure.R" > "$V2_DIR/logs/01_$ds.log" 2>&1 || { echo "FAILED - $V2_DIR/logs/01_$ds.log"; exit 1; }
done
echo "done"
