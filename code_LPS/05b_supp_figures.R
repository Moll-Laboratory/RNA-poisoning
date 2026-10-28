# =============================================================================
# Script 05b (LPS): The arm-comparison supplementary figure.
# =============================================================================
#   A marker dot plot, DecontX-corrected  (checks the SingleR cell-type calls)
#   B S100a8 violin per cell type, uncorrected vs DecontX   (the contaminant here)
#   C Spp1 violin per cell type, uncorrected vs DecontX      (the one from Fig 1)
#   D/E S100a8 UMAP, uncorrected and DecontX
# Reads the small cell-level caches of both arms, which fit in memory together
# (unlike the Seurat objects). No ARM needed.
#
# Both violins are shown on purpose: S100a8 is the gene that leaks in this
# dataset, Spp1 is the gene that leaks in bleomycin and is flat here. The
# contrast is the result, so the figure has to carry both.
# =============================================================================

source(file.path("E:/solo-project-rna-contamination",
                 "code_LPS", "figure_style.R"))

MARKERS <- readRDS(file.path(CACHE_DIR, "markers.rds"))
ARMS    <- c(Uncorrected = "none", DecontX = "decontx")
cells   <- lapply(ARMS, function(a) readRDS(file.path(CACHE_DIR, paste0("cells_", a, ".rds"))))

ct_all      <- do.call(ct_levels_for, unname(cells))
panel_title <- theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11))


# --- Marker dot plot ---------------------------------------------------------
# Cell types on y, canonical markers on x, z-scored per gene so the lineage
# diagonal is visible regardless of absolute expression. Ptprc (CD45) flags
# sorting impurities.

dot_plot <- function(df, title) {
  genes <- intersect(unlist(MARKERS), colnames(df))
  df$cell_type <- droplevels(factor(df$cell_type, levels = ct_all))
  dot <- do.call(rbind, lapply(genes, function(g) {
    v <- split(df[[g]], df$cell_type)
    data.frame(gene = g, cell_type = names(v),
               pct = sapply(v, function(x) 100 * mean(x > 0)), avg = sapply(v, mean))
  }))
  dot$z <- ave(dot$avg, dot$gene, FUN = function(x) if (sd(x) > 0) (x - mean(x)) / sd(x) else 0)
  dot$gene      <- factor(dot$gene, levels = genes)
  dot$cell_type <- factor(dot$cell_type, levels = rev(levels(df$cell_type)))

  ggplot(dot, aes(gene, cell_type)) +
    geom_point(aes(size = pct, colour = z)) +
    scale_colour_gradient2(low = AFTER_COL, mid = "grey92", high = BEFORE_COL,
                           limits = c(-3.8, 3.8), name = "z-scored\nexpression") +
    scale_size_continuous(range = c(0, 4), limits = c(0, 100), name = "% cells\nexpressing") +
    labs(title = title, x = NULL, y = NULL) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          panel.grid.major = element_line(linewidth = 0.2)) +
    panel_title
}


# --- Violin of one gene, uncorrected vs DecontX -------------------------------

violin_of <- function(gene, note) {
  v <- do.call(rbind, lapply(names(cells), function(s)
    data.frame(cell_type = cells[[s]]$cell_type, expr = cells[[s]][[gene]], state = s)))
  v$state     <- factor(v$state, levels = names(cells))
  v$cell_type <- droplevels(factor(v$cell_type, levels = ct_all))

  ggplot(v, aes(cell_type, expr, fill = state)) +
    geom_violin(scale = "width", linewidth = 0.2, width = 0.85, position = position_dodge(0.85)) +
    stat_summary(fun = median, geom = "point", size = 0.8, colour = "black",
                 position = position_dodge(0.85)) +
    scale_fill_manual(values = c(Uncorrected = BEFORE_COL, DecontX = AFTER_COL), name = NULL) +
    labs(title = paste0(gene, " - ", note), x = NULL,
         y = paste0(gene, " (SCT log-normalised)")) +
    theme_classic(base_size = 9) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top",
          plot.title = element_text(face = "bold")) +
    panel_title
}

p_focus   <- violin_of(FOCUS_GENE,   "the false DEG in this dataset")
p_compare <- violin_of(COMPARE_GENE, "the bleomycin false DEG, flat under LPS")


# --- Focus-gene UMAPs, one per arm --------------------------------------------
# Each arm has its own embedding; the two panels share one colour scale.

set.seed(1)
gene_max <- max(sapply(cells, function(d) max(d[[FOCUS_GENE]])))
gene_row <- lapply(names(cells), function(s)
  gene_umap(cells[[s]], FOCUS_GENE, title = s, limit = gene_max) + panel_title)


# --- Assemble -----------------------------------------------------------------

supp <- dot_plot(cells$DecontX, "Cell-type markers (DecontX-corrected)") / p_focus / p_compare /
        (wrap_plots(gene_row, nrow = 1) + plot_layout(guides = "collect")) +
  plot_layout(heights = c(1, 0.8, 0.8, 1.1)) +
  plot_annotation(tag_levels = "A", caption = fig_label(FIG_QC),
                  theme = theme(plot.caption = element_text(size = 12, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = 13, face = "bold"))

message("Supplementary figures:")
save_fig(supp, FIG_QC, width = 10, height = 16)


# --- Per-timepoint dot plots ---------------------------------------------------
# The same marker check done separately at each timepoint, so the cell-type calls
# can be judged where they matter most: D15 rests on only two samples, and a
# reviewer should be able to see that its lineage diagonal still holds.
# Cell types absent from a timepoint simply do not appear in that panel.

dots <- lapply(names(TP_LABELS), function(tp) {
  d <- cells$DecontX[cells$DecontX$timepoint == tp, ]
  n <- if (nrow(d)) paste0(" (n = ", length(unique(d$sample_id)), " samples, ",
                           format(nrow(d), big.mark = ","), " cells)") else ""
  dot_plot(d, paste0(TP_LABELS[[tp]], n))
})

supp_dots <- wrap_plots(dots, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A", caption = fig_label(FIG_DOTS),
                  theme = theme(plot.caption = element_text(size = 12, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = 13, face = "bold"))

save_fig(supp_dots, FIG_DOTS, width = 16, height = 9)
message("\nAll figures written to ", FIG_DIR)
