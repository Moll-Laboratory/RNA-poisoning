#!/usr/bin/env bash
# Light half of the scDblFinder rerun: everything after the heavy passes. Reads
# the caches only (no Seurat object), so it takes minutes, not hours.
# Run after rerun_doublets_heavy.sh has finished.
#
#   bash rerun_doublets_light.sh
#
# Order: per dataset 04 -> 04b -> 05 figures; then the cross-dataset analyses in
# code_all/; then the A4 set and the Word document. One log per step in
# logs/rerun/; the batch stops at the first failure.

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

# --- Mouse bleomycin ------------------------------------------------------------
for a in decontx soupx; do
  run code/04_contamination.R ARM=$a
  run code/04b_pathways.R     ARM=$a
  run code/05_figures.R       ARM=$a
done
run code/05b_supp_figures.R
run code/07_gsea.R
run code/07b_gseaplots.R
run code/08_tcell_kept_scatter.R
run code/10_spp1_macrophage_replicates.R
run code/11_tcell_gsea_change.R
run code/12_spp1_dotplot.R
run code/13_gsea_inflammatory_overlay.R
run code/14_volcano_celltype.R
run code/15_gsea_kept_terms.R
run code/16_gsea_up_counts.R
run code/17_umap_by_timepoint.R
run code/18_composition_arms.R
run code/19_volcano_methods.R
run code/20_suppfig5_gsea.R

# --- Mouse LPS --------------------------------------------------------------------
run code_LPS/04_contamination.R ARM=decontx
run code_LPS/04b_pathways.R     ARM=decontx
run code_LPS/05_figures.R       ARM=decontx

# --- Human IPF --------------------------------------------------------------------
for a in decontx soupx; do
  run code_GSE136831/04_contamination.R ARM=$a
  run code_GSE136831/04b_pathways.R     ARM=$a
  run code_GSE136831/05_figures.R       ARM=$a
done
run code_GSE136831/05b_supp_figures.R
run code_GSE136831/05c_suppfig4.R
run code_GSE136831/06_compare_species.R

# --- Cross-dataset (code_all/) -------------------------------------------------------
run code_all/01_soup_vs_lineage.R
run code_all/02_cell_proportions.R
run code_all/03_deg_pathways.R
run code_all/04_doublet_comparison.R
run code_all/05_soup_convergence.R

# --- A4 set + Word document ------------------------------------------------------------
bash render_A4.sh > logs/rerun/render_A4.log 2>&1 || { echo "FAILED - render_A4"; exit 1; }
run code/09_figures_docx.R

echo "== $(date +%H:%M) light phase done"
