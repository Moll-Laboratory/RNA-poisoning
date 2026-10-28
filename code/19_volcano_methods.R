# =============================================================================
# Script 19: T-cell volcanoes, Uncorrected | DecontX | SoupX side by side (BLM).
# =============================================================================
# For the merged Fig 1 + SoupX supplement: one cell type at one timepoint, the
# uncorrected test and both corrections in one row, same Fig 1 panel style
# (code/volcano.R) and the B / T / NK label set.
#
# Gold points = genes called contamination by BOTH methods (strict call: up
# before, n.s. after, in that method's ambient set; 04), so the highlight is the
# same in all three panels and does not depend on one method. The per-method
# counts are printed.
#   CELL_TYPE="T cells" TP=D14 Rscript code/19_volcano_methods.R
# Output: figures/volcanoes_extra/Volcano_methods_<type>_<tp> (PNG 600 dpi + PDF)
#         plus each volcano alone (PNG 600 dpi)
# =============================================================================

CELL_TYPE <- Sys.getenv("CELL_TYPE", "T cells")
TP        <- Sys.getenv("TP", "D14")

source("E:/solo-project-rna-contamination/code/figure_style.R")
source(file.path(BASE_DIR, "code", "volcano.R"))

ARMS <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
degs <- lapply(ARMS, function(a) readRDS(file.path(CACHE_DIR, paste0("degs_", a, ".rds"))))

calls <- lapply(c(DecontX = "decontx", SoupX = "soupx"), function(a) {
  s <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", a, ".rds")))[[TP]]
  unique(s$gene[s$cell_type == CELL_TYPE])
})
agreed <- intersect(calls$DecontX, calls$SoupX)
message(sprintf("%s %s contamination calls: DecontX %d, SoupX %d, both %d",
                CELL_TYPE, TP, length(calls$DecontX), length(calls$SoupX), length(agreed)))
message("  Spp1 called by: ", paste(names(calls)[sapply(calls, function(g) "Spp1" %in% g)], collapse = ", "))

# Up/down DEG counts per panel, for the text.
for (a in names(ARMS)) {
  d <- degs[[a]][degs[[a]]$cell_type == CELL_TYPE & degs[[a]]$timepoint == TP, ]
  sig <- d$p_val_adj < PADJ_CUT & abs(d$avg_log2FC) > LFC_CUT
  message(sprintf("  %-11s %4d up / %4d down", a, sum(sig & d$avg_log2FC > 0), sum(sig & d$avg_log2FC < 0)))
}

panels <- lapply(names(ARMS), function(a) volcano(degs[[a]], CELL_TYPE, TP, agreed, a, MAC_LABELS))
names(panels) <- names(ARMS)
fig <- wrap_plots(panels, nrow = 1) + plot_annotation(
  caption = paste0(TP, " vs Control. Dashed lines: |log2FC| = 0.58, padj = 0.05; ",
                   "gold points: contamination genes called by both DecontX and SoupX."),
  theme = theme(plot.caption = element_text(size = 7, colour = "grey40")))

out_dir <- file.path(FIG_DIR, "volcanoes_extra")
dir.create(out_dir, showWarnings = FALSE)
name <- paste0("Volcano_methods_", gsub("[^A-Za-z0-9]+", "_", CELL_TYPE), "_", TP)
for (ext in c("png", "pdf"))
  ggsave(file.path(out_dir, paste0(name, ".", ext)), fig, width = 13.5, height = 4.5,
         dpi = 600, bg = "white")
for (a in names(panels))
  ggsave(file.path(out_dir, paste0(name, "_", a, ".png")), panels[[a]], width = 4.6, height = 4.3,
         dpi = 600, bg = "white")
message("Saved figures/volcanoes_extra/", name, " (PNG 600 dpi + PDF) and each volcano alone")
