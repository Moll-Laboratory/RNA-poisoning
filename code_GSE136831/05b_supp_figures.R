# =============================================================================
# Script 05b (GSE136831): Supplementary figures that compare the correction arms side by side.
# =============================================================================
#   SuppFig8  A marker dot plot, DecontX    (checks the authors' published labels)
#             B marker dot plot, SoupX
#             C CCL18 violin per cell type, uncorrected vs SoupX
#   SuppFig9  CCL18 UMAPs for the uncorrected, DecontX and SoupX arms
# Needs no ARM: it reads the small cell-level caches of all three arms, which fit
# in memory together (unlike the Seurat objects).
# =============================================================================

source(file.path("E:/solo-project-rna-contamination",
                 "code_GSE136831", "figure_style.R"))

MARKERS <- readRDS(file.path(CACHE_DIR, "markers.rds"))
ARMS    <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
cells   <- lapply(ARMS, function(a) readRDS(file.path(CACHE_DIR, paste0("cells_", a, ".rds"))))

# One level set across all arms, so shared legends are identical and collect into one.
ct_all <- do.call(ct_levels_for, unname(cells))

panel_title <- theme(plot.title = element_text(hjust = 0.5, face = "bold", size = SZ$panel_title))


# --- Marker dot plot ---------------------------------------------------------
# Cell types on y, canonical markers on x. Expression is z-scored per gene so the
# lineage diagonal is visible regardless of absolute expression. PTPRC (CD45)
# flags non-immune cells; contamination genes are not used as markers.

dot_plot <- function(df, arm_lab) {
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
    scale_size_continuous(range = c(0, SZ$dot_max), limits = c(0, 100), name = "% cells\nexpressing") +
    labs(title = paste0("Cell-type markers (", arm_lab, "-corrected)"), x = NULL, y = NULL) +
    theme_bw(base_size = SZ$panel_base) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          panel.grid.major = element_line(linewidth = 0.2)) +
    panel_title
}


# --- Focus-gene violin, uncorrected vs SoupX ----------------------------------
# SoupX, not DecontX: DecontX also strips the focus gene from the macrophages that
# genuinely express it, so SoupX is the fairer picture of correction per cell type.

viol <- do.call(rbind, lapply(c("Uncorrected", "SoupX"), function(s)
  data.frame(cell_type = cells[[s]]$cell_type, expr = cells[[s]][[FOCUS_GENE]], state = s)))
viol$state     <- factor(viol$state, levels = c("Uncorrected", "SoupX"))
viol$cell_type <- droplevels(factor(viol$cell_type, levels = ct_all))

p_violin <- ggplot(viol, aes(cell_type, expr, fill = state)) +
  geom_violin(scale = "width", linewidth = 0.2, width = 0.85, position = position_dodge(0.85)) +
  stat_summary(fun = median, geom = "point", size = 0.8, colour = "black",
               position = position_dodge(0.85)) +
  scale_fill_manual(values = c(Uncorrected = BEFORE_COL, SoupX = AFTER_COL), name = NULL) +
  labs(title = paste0(FOCUS_GENE, " expression before and after SoupX correction"),
       x = NULL, y = paste0(FOCUS_GENE, " (SCT log-normalised)")) +
  theme_classic(base_size = SZ$panel_base) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top",
        plot.title = element_text(face = "bold.italic")) +
  panel_title


# --- SuppFig8 -------------------------------------------------------------------

supp_qc <- dot_plot(cells$DecontX, "DecontX") / dot_plot(cells$SoupX, "SoupX") / p_violin +
  plot_layout(heights = c(1, 1, 0.9)) +
  plot_annotation(tag_levels = "A", caption = fig_label(SUPP_QC),
                  theme = theme(plot.caption = element_text(size = SZ$caption, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag, face = "bold"))

message("Supplementary figures:")
save_fig(supp_qc, SUPP_QC, width = 10, height = 13.5)
save_figure_folder(supp_qc, list(
  A_markers_DecontX = panel(dot_plot(cells$DecontX, "DecontX"), 10, 4.8),
  B_markers_SoupX   = panel(dot_plot(cells$SoupX, "SoupX"), 10, 4.8),
  C_violin          = panel(p_violin, 10, 4.3)), SUPP_QC, width = 10, height = 13.5)


# --- SuppFig9: UMAPs per arm -----------------------------------------------------
# One row, one panel per arm: the same cells, the same gene, three corrections. The
# cell-type map stays in the main figure - repeating it here only confused the eye.
# Each arm has its own embedding; the three panels share one colour scale.

set.seed(1)
gene_max <- max(sapply(cells, function(d) max(d[[FOCUS_GENE]])))
gene_row <- lapply(names(cells), function(s)
  gene_umap(cells[[s]], FOCUS_GENE, title = s, limit = gene_max) + panel_title)

supp_umap <- wrap_plots(gene_row, nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A", caption = fig_label(SUPP_UMAP),
                  theme = theme(plot.caption = element_text(size = SZ$caption, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag, face = "bold"))

save_fig(supp_umap, SUPP_UMAP, width = 13, height = 5, a4_h = 3.2)
save_figure_folder(supp_umap,
  setNames(lapply(gene_row, panel, width = 5, height = 4.6),
           paste0(LETTERS[seq_along(gene_row)], "_", FOCUS_GENE, "_", names(cells))),
  SUPP_UMAP, width = 13, height = 5)

message("\nAll figures written to ", FIG_DIR)
