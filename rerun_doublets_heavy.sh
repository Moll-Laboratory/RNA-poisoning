#!/usr/bin/env bash
# Heavy half of the scDblFinder rerun (Task 1): doublet calls, the pipelines and
# the extraction passes - every step that loads a Seurat object. Strictly one R
# process at a time (only one object fits in RAM). Several hours in total.
#
#   bash rerun_doublets_heavy.sh            # all three datasets
#
# The light half (04 onwards: contamination sets, pathways, figures) reads only
# the caches and is run afterwards with rerun_doublets_light.sh.
# The pre-doublet results are kept in _pre_doublets/ for comparison.
# One log per step in logs/rerun/; the batch stops at the first failure.

set -euo pipefail
cd "$(dirname "$0")"
RSCRIPT="${RSCRIPT:-/c/Program Files/R/R-4.4.0/bin/Rscript.exe}"
mkdir -p logs/rerun

run() {  # run <script> [VAR=value ...]
  local script=$1; shift
  local log="logs/rerun/$(dirname "$script")_$(basename "$script" .R)${1:+_${1#*=}}.log"
  echo "== $(date +%H:%M) $script $*"
  env "$@" "$RSCRIPT" "$script" > "$log" 2>&1 || { echo "FAILED - see $log"; tail -20 "$log"; exit 1; }
}

# --- Mouse bleomycin (GSE280003) ---------------------------------------------
run code/02a_doublets.R
for a in none decontx soupx; do run code/02_pipeline.R CORRECTION=$a; done
for a in none decontx soupx; do run code/03_extract.R ARM=$a; done
for a in decontx soupx;      do run code/03b_ambient_profile.R ARM=$a; done
run code/06_soupx_rho.R

# --- Mouse LPS (GSE280003) -----------------------------------------------------
run code_LPS/02a_doublets.R
for a in none decontx; do run code_LPS/02_pipeline.R CORRECTION=$a; done
for a in none decontx; do run code_LPS/03_extract.R ARM=$a; done
run code_LPS/03b_ambient_profile.R ARM=decontx

# --- Human IPF (GSE136831) -----------------------------------------------------
run code_GSE136831/02a_doublets.R
for a in none decontx soupx; do run code_GSE136831/02_pipeline.R CORRECTION=$a; done
for a in none decontx soupx; do run code_GSE136831/03_extract.R ARM=$a; done
for a in decontx soupx;      do run code_GSE136831/03b_ambient_profile.R ARM=$a; done

echo "== $(date +%H:%M) heavy phase done"
