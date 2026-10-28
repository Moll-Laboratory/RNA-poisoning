# =============================================================================
# Shared volcano panel (mouse BLM): sourced by 05_figures.R and 14_volcano_celltype.R
# =============================================================================
# One place for the volcano style, so every before/after pair in the project -
# Fig 1 C-E, the volcano folders, and any extra cell type - looks the same.
# Needs figure_style.R sourced first (SZ, rast, ggrepel).
# =============================================================================

LFC_CUT  <- 0.58   # project DEG thresholds: |log2FC| > 0.58, padj < 0.05
PADJ_CUT <- 0.05

# Genes labelled on the B / T / NK volcanoes: the macrophage markers that
# contaminate them, plus Spp1.
MAC_LABELS <- c("Spp1", "Apoe", "Ctsb", "Ctsd", "Lyz2", "C1qa", "Fn1")

# One volcano for one cell type at one timepoint. Gold points = the contamination
# calls passed in (`contam_genes`); `label_genes` are named where detected.
volcano <- function(degs, ct, tp, contam_genes, state, label_genes) {
  d <- degs[degs$cell_type == ct & degs$timepoint == tp, ]
  if (nrow(d) == 0) return(NULL)

  # padj can underflow to 0; floor it so -log10 stays finite.
  d$nlp <- -log10(pmax(d$p_val_adj, 1e-300))
  d$class <- ifelse(d$p_val_adj < PADJ_CUT & abs(d$avg_log2FC) > LFC_CUT,
                    ifelse(d$avg_log2FC > 0, "Up", "Down"), "NS")
  d$is_contam <- d$gene %in% contam_genes

  # A gene that fell below detection after correction has no row here, so it is
  # simply not labelled on that side.
  lab <- d[d$gene %in% label_genes, ]

  rast(ggplot(d, aes(avg_log2FC, nlp)) +
    geom_point(aes(colour = class), size = SZ$volc_pt, alpha = 0.5) +
    geom_point(data = d[d$is_contam, ], colour = "#B7950B", size = SZ$volc_hit) +
    geom_hline(yintercept = -log10(PADJ_CUT), linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = gene), size = SZ$gene_lab, max.overlaps = Inf,
                    min.segment.length = 0, segment.size = 0.3, box.padding = 0.6,
                    colour = "black", fontface = "bold.italic") +
    scale_colour_manual(values = c(Up = "#C0392B", Down = "#2471A3", NS = "grey80"),
                        guide = "none") +
    labs(title = paste0(ct, " - ", state), x = "log2 fold change", y = "-log10 padj") +
    theme_classic(base_size = SZ$panel_base) +
    theme(plot.title = element_text(hjust = 0.5)))
}
