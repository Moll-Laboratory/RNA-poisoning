# =============================================================================
# Script 20: Supplementary Figure 5 - ambient RNA creates false pathway-level
#            differences (mouse BLM, D14 vs Control, GSEA GO BP).
# =============================================================================
#   A  Significantly UPregulated GO pathways in T, B and NK cells, uncorrected vs
#      corrected (DecontX)            - from 16_gsea_up_counts.R
#   B  Positive regulation of inflammatory response in T cells: two gseaplot2
#      columns, uncorrected (left) and DecontX (right), shared RES axis, NES / p /
#      padj above each               - from 13_gsea_inflammatory_overlay.R
#   C  Significantly DOWNregulated GO pathways, same layout as A - from 16
#
# Panel B is the side-by-side version (Biel, 2026-10-25). The overlaid version
# (both RES curves on one axis) is still available: PANEL_B=overlay.
#
# The panels are not redrawn here: 16 and 13 are run in private environments and
# their plot objects reused, so this figure always matches the standalone files.
# (Running them also refreshes those files - harmless.)
#
# Default canvas -> figures/SuppFig5 (PDF + PNG) and final-figures/SupFig 5/
# (full figure + each panel, PNG 600 dpi).
#   A4=1 Rscript code/20_suppfig5_gsea.R   -> final-figures/SuppFig5_A4 (one A4 page)
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")   # save_fig, fig_label, A4, SZ

FIG_NAME <- "SuppFig5"
PANEL_B  <- Sys.getenv("PANEL_B", "sidebyside")   # "sidebyside" (paper) | "overlay"

# --- Panels, taken from the scripts that own them ---------------------------------
run_quietly <- function(script) {
  e <- new.env()
  suppressMessages(sys.source(file.path(BASE_DIR, "code", script), envir = e))
  e
}
counts <- run_quietly("16_gsea_up_counts.R")
gsea   <- run_quietly("13_gsea_inflammatory_overlay.R")

pA <- counts$figs$GSEA_up_counts_D14
pB <- if (PANEL_B == "overlay") gsea$fig else gsea$side   # side = the two gseaplot2 columns
pC <- counts$figs$GSEA_down_counts_D14

# Left margin inside each panel so the A / B / C tags never sit on a y-axis title.
TAG_ROOM <- theme(plot.margin = margin(6, 6, 6, 22))
pA_fig <- pA + TAG_ROOM
pC_fig <- pC + TAG_ROOM
pB_fig <- if (PANEL_B == "overlay") pB & theme(plot.margin = margin(2, 8, 2, 22)) else
  pB + theme(plot.margin = margin(2, 8, 2, 22))

# --- Assemble ---------------------------------------------------------------------------
# B is itself a multi-panel plot; wrap_elements keeps it as one tagged panel.
b_height <- if (PANEL_B == "overlay") (if (A4) 1.55 else 1.45) else 1.25
main <- wrap_elements(full = pA_fig) / wrap_elements(full = pB_fig) / wrap_elements(full = pC_fig) +
  plot_layout(heights = c(1, b_height, 1)) +
  plot_annotation(tag_levels = "A", caption = fig_label(FIG_NAME),
                  theme = theme(plot.caption = element_text(size = SZ$caption, face = "bold",
                                                            colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag + 2, face = "bold"))

message("Figure (panel B = ", PANEL_B, "):")
save_fig(main, FIG_NAME, width = 11, height = 15)
save_figure_folder(main, list(
  A_upregulated_pathway_counts   = panel(pA, 8.5, 4.2),
  B_inflammatory_response_GSEA   = panel(pB, if (PANEL_B == "overlay") 7.5 else 11,
                                         if (PANEL_B == "overlay") 6 else 5.5),
  C_downregulated_pathway_counts = panel(pC, 8.5, 4.2)), FIG_NAME, width = 11, height = 15)
