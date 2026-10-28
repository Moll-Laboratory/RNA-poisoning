# =============================================================================
# Script 14: Before/after volcano pair for any cell type, Fig 1 style (BLM).
# =============================================================================
# The same panel as Fig 1 C-E (code/volcano.R), with the B / T / NK label set,
# for a cell type the main figure does not show. Default: fibroblasts at D14.
#   CELL_TYPE=Fibroblasts TP=D14 Rscript code/14_volcano_celltype.R
#
# Gold points = the strict contamination calls for this cell type at this
# timepoint (up before correction, n.s. after, in the ambient set; 04).
# Also prints how many DEGs each side has and which genes were called.
# Output: figures/volcanoes_extra/Volcano_<type>_<tp>  (pair, PNG 600 dpi + PDF)
#         plus each volcano alone (_uncorrected / _corrected, PNG 600 dpi)
# =============================================================================

CELL_TYPE <- Sys.getenv("CELL_TYPE", "Fibroblasts")
TP        <- Sys.getenv("TP", "D14")
ARM       <- "decontx"

source("E:/solo-project-rna-contamination/code/figure_style.R")
source(file.path(BASE_DIR, "code", "volcano.R"))

degs_before <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
degs_after  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))
sets        <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))
calls       <- sets[[TP]]
contam      <- unique(calls$gene[calls$cell_type == CELL_TYPE])

# DEG counts each side, so the panel can be read against numbers.
count_degs <- function(d) {
  d <- d[d$cell_type == CELL_TYPE & d$timepoint == TP, ]
  sig <- d$p_val_adj < PADJ_CUT & abs(d$avg_log2FC) > LFC_CUT
  c(cells = d$n_cells_tp[1], up = sum(sig & d$avg_log2FC > 0), down = sum(sig & d$avg_log2FC < 0))
}
nb <- count_degs(degs_before); na <- count_degs(degs_after)
stopifnot(!is.na(nb["cells"]), !is.na(na["cells"]))   # cell type must be tested in both arms
message(sprintf("%s %s vs D00 | uncorrected: %d cells, %d up / %d down | DecontX: %d cells, %d up / %d down",
                CELL_TYPE, TP, nb["cells"], nb["up"], nb["down"], na["cells"], na["up"], na["down"]))
mine <- calls[calls$cell_type == CELL_TYPE, ]
message(sprintf("Contamination calls (gold): %d genes, by ambient rank - %s", length(contam),
                paste(head(mine$gene[order(mine$ambient_rank)], 15), collapse = ", ")))

p1 <- volcano(degs_before, CELL_TYPE, TP, contam, "Uncorrected", MAC_LABELS)
p2 <- volcano(degs_after,  CELL_TYPE, TP, contam, "Corrected",   MAC_LABELS)
pair <- (p1 | p2) + plot_annotation(
  caption = paste0(TP, " vs Control. Corrected = DecontX. Dashed lines: |log2FC| = 0.58, padj = 0.05; ",
                   "gold points: ", TP, " contamination genes."),
  theme = theme(plot.caption = element_text(size = 7, colour = "grey40")))

out_dir <- file.path(FIG_DIR, "volcanoes_extra")
dir.create(out_dir, showWarnings = FALSE)
name <- paste0("Volcano_", gsub("[^A-Za-z0-9]+", "_", CELL_TYPE), "_", TP)
for (ext in c("png", "pdf"))
  ggsave(file.path(out_dir, paste0(name, ".", ext)), pair, width = 9, height = 4.5,
         dpi = 600, bg = "white")
ggsave(file.path(out_dir, paste0(name, "_uncorrected.png")), p1, width = 4.6, height = 4.3, dpi = 600, bg = "white")
ggsave(file.path(out_dir, paste0(name, "_corrected.png")),   p2, width = 4.6, height = 4.3, dpi = 600, bg = "white")
message("Saved figures/volcanoes_extra/", name, " (pair PNG 600 dpi + PDF, and each volcano alone)")
