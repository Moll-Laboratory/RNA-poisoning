# =============================================================================
# Script 16: How many GO BP pathways are UP / DOWN in B, T and NK cells,
#            before vs after DecontX? (D14 vs Control)
# =============================================================================
# The headline number behind 11 / 15: count every GO BP term significantly UP
# (padj < 0.05, NES > 0) or DOWN (NES < 0) in the GSEA of each lymphocyte at D14,
# uncorrected vs DecontX-corrected. Counted from each arm's full gseaResult
# (every term tested, pvalueCutoff = 1 in 07_gsea.R), so a term that only becomes
# significant after correction is counted too.
#
# Two figures, each three panels side by side (T, B, NK), every panel its own
# y axis; red = uncorrected, grey = corrected; count on top of each bar. Kept
# deliberately bare (no title or subtitle) for figure assembly.
# Reads data/gsea_D14.rds.
# Output: figures/gsea/GSEA_up_counts_D14, GSEA_down_counts_D14 (PNG 600 dpi + PDF)
#         and data/gsea_counts_D14.csv
# =============================================================================

suppressPackageStartupMessages(library(clusterProfiler))
source("E:/solo-project-rna-contamination/code/figure_style.R")

CELL_TYPES <- c("T cells", "B cells", "NK cells")
ARMS       <- c(Uncorrected = "none", Corrected = "decontx")
PADJ_CUT   <- 0.05
GSEA_DIR   <- file.path(FIG_DIR, "gsea")

g <- readRDS(file.path(DATA_DIR, "gsea_D14.rds"))

counts <- do.call(rbind, lapply(CELL_TYPES, function(ct) do.call(rbind, lapply(names(ARMS), function(a) {
  r <- g$gsea[[ARMS[[a]]]][[ct]]@result
  data.frame(cell_type = ct, arm = a, tested = nrow(r),
             up   = sum(r$p.adjust < PADJ_CUT & r$NES > 0),
             down = sum(r$p.adjust < PADJ_CUT & r$NES < 0))
}))))
counts$cell_type <- factor(counts$cell_type, levels = CELL_TYPES)
counts$arm       <- factor(counts$arm, levels = names(ARMS))
print(counts, row.names = FALSE)

count_plot <- function(column, y_title) {
  ggplot(counts, aes(arm, .data[[column]], fill = arm)) +
    geom_col(width = 0.6, colour = "black", linewidth = 0.5) +
    geom_text(aes(label = .data[[column]]), vjust = -0.5, size = 4.2, fontface = "bold") +
    facet_wrap(~cell_type, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(Uncorrected = BEFORE_COL, Corrected = "grey80"), guide = "none") +
    # Each panel its own axis; headroom so the count above the tallest bar fits.
    scale_y_continuous(expand = expansion(mult = c(0, 0.14)), limits = c(0, NA)) +
    labs(x = NULL, y = y_title) +
    theme_classic(base_size = 12) +
    theme(axis.text = element_text(colour = "black"),
          axis.text.x = element_text(size = 11),
          axis.line = element_line(linewidth = 0.5), axis.ticks = element_line(colour = "black"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 12),
          panel.spacing = unit(1.4, "lines"))
}

dir.create(GSEA_DIR, showWarnings = FALSE)
figs <- list(GSEA_up_counts_D14   = count_plot("up",   "Significantly upregulated pathways (n)"),
             GSEA_down_counts_D14 = count_plot("down", "Significantly downregulated pathways (n)"))
for (name in names(figs)) for (ext in c("png", "pdf"))
  ggsave(file.path(GSEA_DIR, paste0(name, ".", ext)), figs[[name]], width = 8.5, height = 4.2,
         dpi = 600, bg = "white")
write.csv(counts, file.path(DATA_DIR, "gsea_counts_D14.csv"), row.names = FALSE)
message("Saved figures/gsea/GSEA_up_counts_D14 and GSEA_down_counts_D14 (PNG 600 dpi + PDF)")
