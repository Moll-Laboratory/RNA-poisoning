# =============================================================================
# Script 13: One GSEA plot, uncorrected and DecontX overlaid (T cells, D14).
# =============================================================================
# The classic gseaplot2 layout, but with BOTH arms on the same axes so the term's
# fate is visible in one panel:
#   top     running enrichment score, red = uncorrected, blue = DecontX, with
#           NES, p and padj for each arm
#   middle  tick rails, one row per arm: one tick per gene of the term at its rank
#   bottom  the ranked metric (log2FC, D14 vs Control) of each arm
# gseaplot2 itself draws several terms from ONE gseaResult, not one term from two
# runs, so the curves are taken from enrichplot's own running-score helper
# (gsInfo, the function gseaplot2 calls) and drawn here in the same style.
# The two rankings differ slightly in length (genes tested per arm), so the x
# axis is each gene's rank in its own list.
#
# Reads data/gsea_D14.rds (07_gsea.R). Change TERM / CELL_TYPE to draw another.
# Output: figures/gsea/GSEA_overlay_<cell type>_<GO ID> and GSEA_sidebyside_<cell type>_<GO ID>
#         (PNG 600 dpi + PDF); the side-by-side panels are drawn by gseaplot2 itself.
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
})
source("E:/solo-project-rna-contamination/code/figure_style.R")   # ggplot2, patchwork, colours

CELL_TYPE <- "T cells"
TERM      <- "GO:0050729"     # positive regulation of inflammatory response
ARM_COL   <- c(Uncorrected = BEFORE_COL, DecontX = AFTER_COL)   # red / blue, as everywhere
GSEA_DIR  <- file.path(FIG_DIR, "gsea")

g    <- readRDS(file.path(DATA_DIR, "gsea_D14.rds"))
runs <- list(Uncorrected = g$gsea$none[[CELL_TYPE]], DecontX = g$gsea$decontx[[CELL_TYPE]])

# Running score, tick positions and ranked metric for each arm.
info <- do.call(rbind, lapply(names(runs), function(a) {
  x <- enrichplot:::gsInfo(runs[[a]], TERM)
  x$arm <- a
  x
}))
info$arm <- factor(info$arm, levels = names(runs))
term_name <- info$Description[1]

# NES / p / padj per arm, straight from each gseaResult.
stats <- do.call(rbind, lapply(names(runs), function(a) {
  r <- runs[[a]]@result
  r <- r[r$ID == TERM, ]
  data.frame(arm = a, NES = r$NES, p = r$pvalue, padj = r$p.adjust, size = r$setSize)
}))
stats$label <- sprintf("%s:  NES %.2f   p = %s   padj = %s", stats$arm, stats$NES,
                       formatC(stats$p, format = "g", digits = 2),
                       formatC(stats$padj, format = "g", digits = 2))
print(stats[, c("arm", "NES", "p", "padj", "size")], row.names = FALSE)

x_max <- max(info$x)
base  <- theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "black"), plot.margin = margin(2, 8, 2, 8))

# --- Top: running enrichment score ------------------------------------------------
p_es <- ggplot(info, aes(x, runningScore, colour = arm)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_line(linewidth = 0.9) +
  annotate("label", x = x_max, y = max(info$runningScore), hjust = 1, vjust = 1,
           label = paste(stats$label, collapse = "\n"), size = 3,
           lineheight = 1.15, family = "") +
  scale_colour_manual(values = ARM_COL, name = NULL) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, x_max)) +
  labs(y = "Running Enrichment Score (RES)", x = NULL) +
  base +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        legend.position = c(0.02, 0.06), legend.justification = c(0, 0),
        legend.background = element_blank(), legend.key.width = unit(0.8, "cm"))

# --- Middle: tick rails, one row per arm -----------------------------------------------
ticks <- info[info$position == 1, ]
ticks$row <- as.integer(ticks$arm)      # Uncorrected = 1 (top), DecontX = 2
p_ticks <- ggplot(ticks) +
  geom_linerange(aes(x = x, ymin = -row + 0.1, ymax = -row + 0.9, colour = arm), linewidth = 0.35) +
  scale_colour_manual(values = ARM_COL, guide = "none") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, x_max)) +
  scale_y_continuous(breaks = -(1:2) + 0.5, labels = names(runs), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  base +
  theme(axis.text.x = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4))

# --- Bottom: ranked metric -----------------------------------------------------------------
p_rank <- ggplot(info, aes(x, geneList, colour = arm)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_line(linewidth = 0.5, alpha = 0.85) +
  scale_colour_manual(values = ARM_COL, guide = "none") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, x_max)) +
  labs(x = "Rank in ordered gene list (D14 vs Control, log2FC)", y = "Ranked metric\n(log2FC)") +
  base

fig <- p_es / p_ticks / p_rank +
  plot_layout(heights = c(2.4, 0.55, 1)) +
  plot_annotation(
    title = paste0(CELL_TYPE, " - ", paste0(toupper(substr(term_name, 1, 1)), substring(term_name, 2))),
    subtitle = paste0(TERM, ", Day 14 vs Control, GSEA on the full ranked gene list"),
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
                  plot.subtitle = element_text(hjust = 0.5, colour = "grey30", size = 9)))

dir.create(GSEA_DIR, showWarnings = FALSE)
name <- sprintf("GSEA_overlay_%s_%s", gsub(" ", "_", CELL_TYPE), gsub(":", "", TERM))
for (ext in c("png", "pdf"))
  ggsave(file.path(GSEA_DIR, paste0(name, ".", ext)), fig, width = 7.5, height = 6,
         dpi = 600, bg = "white")
message("Saved figures/gsea/", name, " (PNG 600 dpi + PDF)")


# =============================================================================
# Side-by-side version, drawn by enrichplot::gseaplot2 itself
# =============================================================================
# Same term, one standard gseaplot2 column per arm, both on the same RES axis.
# Because these panels come straight from gseaplot2, they also check the overlay
# above: each curve there must be identical to the one here (tested below).

suppressPackageStartupMessages(library(cowplot))

# 1. Numerical check: the overlay's curves vs gseaplot2's own data, and each
#    curve's extreme vs the enrichment score clusterProfiler reports.
for (a in names(runs)) {
  gp  <- gseaplot2(runs[[a]], geneSetID = TERM, subplots = 1:3)   # list; [[1]] = RES panel
  ov  <- info[info$arm == a, ]
  es  <- runs[[a]]@result$enrichmentScore[runs[[a]]@result$ID == TERM]
  ext <- ov$runningScore[which.max(abs(ov$runningScore))]
  diff <- max(abs(gp[[1]]$data$runningScore - ov$runningScore))
  message(sprintf("Check %-11s max |overlay - gseaplot2| = %.1e | curve extreme %.4f vs ES %.4f",
                  a, diff, ext, es))
  stopifnot(diff < 1e-12, abs(ext - es) < 1e-6)
}

# 2. The two gseaplot2 columns, RES axis shared so the heights compare directly.
res_lim <- range(info$runningScore) + c(-0.05, 0.05)
column <- function(a) {
  p <- gseaplot2(runs[[a]], geneSetID = TERM, color = ARM_COL[[a]],
                 base_size = 10, rel_heights = c(1.5, 0.5, 1), subplots = 1:3)
  s <- stats[stats$arm == a, ]
  p[[1]] <- p[[1]] + scale_y_continuous(limits = res_lim) +
    labs(title = a, subtitle = sprintf("NES %.2f   p = %s   padj = %s", s$NES,
                                       formatC(s$p, format = "g", digits = 2),
                                       formatC(s$padj, format = "g", digits = 2)),
         y = "Running Enrichment\nScore (RES)") +   # two lines: fits a narrow column
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 11, colour = ARM_COL[[a]]),
          plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey20"))
  plot_grid(plotlist = p, ncol = 1, align = "v", axis = "lr", rel_heights = c(1.5, 0.5, 1)) +
    theme(plot.margin = margin(r = 0.4, l = 0.2, unit = "cm"))
}

header <- ggdraw() + draw_label(
  paste0(CELL_TYPE, " - ", paste0(toupper(substr(term_name, 1, 1)), substring(term_name, 2)),
         " (", TERM, "), Day 14 vs Control"), fontface = "bold", size = 12)
side <- plot_grid(header, plot_grid(column("Uncorrected"), column("DecontX"), ncol = 2),
                  ncol = 1, rel_heights = c(0.07, 1))

name2 <- sprintf("GSEA_sidebyside_%s_%s", gsub(" ", "_", CELL_TYPE), gsub(":", "", TERM))
for (ext in c("png", "pdf"))
  ggsave(file.path(GSEA_DIR, paste0(name2, ".", ext)), side, width = 11, height = 5.5,
         dpi = 600, bg = "white")
message("Saved figures/gsea/", name2, " (PNG 600 dpi + PDF)")
