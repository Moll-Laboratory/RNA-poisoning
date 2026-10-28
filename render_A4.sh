#!/usr/bin/env bash
# Re-render all 11 numbered figures as exact A4 portrait pages into final-figures/.
# Reads the caches in data*/cache/ only - no Seurat object is loaded, so this is
# light on RAM and takes a couple of minutes.
#
#   bash render_A4.sh
#
# The default 15 x 15.5 in figures in figures*/ are not touched; drop A4=1 from a
# line below to rebuild one of those instead. See CLAUDE.md, "File output".

set -euo pipefail
cd "$(dirname "$0")"

RSCRIPT="${RSCRIPT:-/c/Program Files/R/R-4.4.0/bin/Rscript.exe}"

run() {  # run <ARM> <script>   -- stops the whole batch on the first failure
  echo "== $2 (ARM=$1)"
  A4=1 ARM="$1" "$RSCRIPT" "$2"
}

run decontx code/05_figures.R            # Fig 1
run soupx   code/05_figures.R            # Supp Fig 1
run decontx code/05b_supp_figures.R      # Supp Figs 2, 3
run decontx code_LPS/05_figures.R        # Supp Fig 4
run decontx code/20_suppfig5_gsea.R      # Supp Fig 5 (T / B / NK GSEA)
run decontx code_GSE136831/05c_suppfig4.R   # Supp Fig 6 (IPF atlas)
run decontx code_GSE136831/05_figures.R     # Fig 2
run soupx   code_GSE136831/05_figures.R     # Supp Fig 7
run decontx code_GSE136831/05b_supp_figures.R   # Supp Figs 8, 9

echo
echo "Done. 11 figures (PDF + PNG) in final-figures/ as <name>_A4."
