# =============================================================================
# Script 17: Cell-type UMAP split by timepoint (BLM), one boxed panel each.
# =============================================================================
# Fig 1 A shows every timepoint on one UMAP; this shows Control, Day 7 and Day 14
# side by side so the change in composition is visible at a glance.
#   * One shared embedding (the DecontX arm, as in Fig 1) and identical axis
#     limits in all three panels, so a position means the same cell state.
#   * Each panel in a closed black box; no ticks or grid.
#   * Cell-type colours = CT_COLOURS (as everywhere); the legend keys are filled
#     circles with a black outline. The points themselves stay outline-free:
#     ~30k outlined circles would turn the plot grey.
# Reads the 03 cache only. Output: figures/UMAP_celltype_by_timepoint (PNG 600 dpi
# + PDF) and each panel alone.
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")

ARM   <- "decontx"
cells <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
ct_levels <- ct_levels_for(cells)
cells$cell_type <- factor(cells$cell_type, levels = ct_levels)
cells$condition <- factor(cells$condition, levels = names(CONDITION_COLOURS))

xlim <- range(cells$UMAP_1); ylim <- range(cells$UMAP_2)
print(table(cells$condition))

set.seed(1)   # point order is shuffled so no cell type is drawn on top of all others
umap_tp <- function(cond) {
  d <- cells[cells$condition == cond, ]
  d <- d[sample(nrow(d)), ]
  ggplot(d, aes(UMAP_1, UMAP_2, colour = cell_type, fill = cell_type)) +
    geom_point(size = 0.25, alpha = 0.8, shape = 16, show.legend = TRUE) +
    scale_colour_manual(values = CT_COLOURS, drop = FALSE, name = NULL) +
    scale_fill_manual(values = CT_COLOURS, drop = FALSE, name = NULL) +
    # The legend is drawn from the FILL scale: shape 21 = filled circle with an
    # outline, so the key gets the cell-type colour inside a black contour. The
    # colour scale (what the points actually use) keeps no legend of its own.
    guides(fill = guide_legend(nrow = 2, override.aes = list(shape = 21, size = 3.2, alpha = 1,
                                                              colour = "black", stroke = 0.5)),
           colour = "none") +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(title = CONDITION_LABELS[[cond]], x = "UMAP 1", y = "UMAP 2") +
    theme_bw(base_size = 11) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
          axis.title = element_text(colour = "black"),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
          legend.position = "bottom", legend.text = element_text(size = 10),
          legend.key = element_blank())
}

panels <- lapply(names(CONDITION_COLOURS), umap_tp)
names(panels) <- names(CONDITION_COLOURS)
fig <- wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

for (ext in c("png", "pdf"))
  ggsave(file.path(FIG_DIR, paste0("UMAP_celltype_by_timepoint.", ext)), fig,
         width = 13, height = 5.2, dpi = 600, bg = "white")

# Each panel alone (legend kept, so any one can be used by itself).
for (cond in names(panels))
  ggsave(file.path(FIG_DIR, paste0("UMAP_celltype_", cond, ".png")), panels[[cond]],
         width = 5, height = 5.6, dpi = 600, bg = "white")
message("Saved figures/UMAP_celltype_by_timepoint (PNG 600 dpi + PDF) and one PNG per timepoint")


# =============================================================================
# 3 x 3 grid: rows = Uncorrected / DecontX / SoupX, columns = Control / D7 / D14
# =============================================================================
# For the merged Fig 1 + SoupX supplement. theme_bw facets: every panel boxed in
# black, grey title strips (conditions on top, correction on the right).
# Each arm is its own Seurat object with its own UMAP, so a row shares one
# embedding and one set of axis limits, but rows are NOT the same coordinate
# system - compare composition within a row, not positions between rows.
# Cell-type levels are the union over the three arms (ILC is only called in the
# uncorrected arm, Epithelial cells only in SoupX), so one legend serves all.

GRID_ARMS <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
grid_cells <- lapply(GRID_ARMS, function(a) readRDS(file.path(CACHE_DIR, paste0("cells_", a, ".rds"))))
grid_levels <- do.call(ct_levels_for, unname(grid_cells))

grid_row <- function(arm, first) {
  d <- grid_cells[[arm]]
  d$cell_type <- factor(d$cell_type, levels = grid_levels)
  d$condition <- factor(d$condition, levels = names(CONDITION_COLOURS), labels = CONDITION_LABELS)
  d$arm       <- arm
  d <- d[sample(nrow(d)), ]
  p <- ggplot(d, aes(UMAP_1, UMAP_2, colour = cell_type, fill = cell_type)) +
    geom_point(size = 0.2, alpha = 0.8, shape = 16, show.legend = TRUE) +
    facet_grid(arm ~ condition) +
    scale_colour_manual(values = CT_COLOURS, drop = FALSE, name = NULL) +
    scale_fill_manual(values = CT_COLOURS, drop = FALSE, name = NULL) +
    guides(fill = guide_legend(nrow = 2, override.aes = list(shape = 21, size = 3.2, alpha = 1,
                                                              colour = "black", stroke = 0.5)),
           colour = "none") +
    labs(x = if (arm == "SoupX") "UMAP 1" else NULL, y = "UMAP 2") +
    theme_bw(base_size = 11) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
          strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.7),
          strip.text = element_text(face = "bold", size = 11, colour = "black"),
          axis.title = element_text(colour = "black"),
          legend.position = "bottom", legend.text = element_text(size = 10),
          legend.key = element_blank())
  # Condition strips only on the top row; the method strip stays on every row.
  if (!first) p <- p + theme(strip.text.x = element_blank(), strip.background.x = element_blank())
  p
}

set.seed(1)
grid <- wrap_plots(lapply(seq_along(GRID_ARMS), function(i) grid_row(names(GRID_ARMS)[i], i == 1)),
                   ncol = 1) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

for (ext in c("png", "pdf"))
  ggsave(file.path(FIG_DIR, paste0("UMAP_celltype_grid_arms.", ext)), grid,
         width = 12, height = 13, dpi = 600, bg = "white")
message("Saved figures/UMAP_celltype_grid_arms (3 x 3, PNG 600 dpi + PDF)")
