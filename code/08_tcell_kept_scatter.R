# =============================================================================
# 08_tcell_kept_scatter.R
# T-cell up-DEGs (bleomycin vs Control), log2FC before vs after DecontX.
# Shows that the genuine T-cell response survives correction while the
# macrophage soup genes fall off the diagonal.
# Reads the 03 caches and the 03b ambient profile only.
# Output: figures/SuppFig_Tcell_kept_DEGs (PDF + PNG), unnumbered extra.
# =============================================================================

library(ggplot2)
source("E:/solo-project-rna-contamination/code/figure_style.R")

LFC  <- 0.58   # project DEG thresholds
PADJ <- 0.05
CELL_TYPE <- "T cells"

# Interpretable kept genes to label (from the kept list; technical genes left out).
KEPT_LABELS <- c("Cd69", "Fosb", "Fos", "Jun", "Socs3", "Bcl3", "Tcf7", "Sell", "Ly6e", "Ly6a")
N_LOST_LABELS <- 10   # label the lost ambient genes with the highest ambient rank ...
BIG_LFC <- 1.5        # ... plus any lost ambient gene that was strongly UP before
ALWAYS_LABEL <- "Spp1"

# --- Data ----------------------------------------------------------------------
un <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
dx <- readRDS(file.path(CACHE_DIR, "degs_decontx.rds"))
un <- un[un$cell_type == CELL_TYPE, ]
dx <- dx[dx$cell_type == CELL_TYPE, ]

# Ambient set = genes covering the top 80% of DecontX-removed counts (as in 04).
amb <- readRDS(file.path(DATA_DIR, "ambient_profile_decontx.rds"))
amb_set <- amb$gene[amb$cum_share <= 0.8]

# Start from every gene UP before correction; attach its DecontX result (NA = not tested after).
up <- un[un$avg_log2FC > LFC & un$p_val_adj < PADJ, c("gene", "timepoint", "avg_log2FC")]
names(up)[3] <- "lfc_un"
dx_key <- paste(dx$gene, dx$timepoint)
i <- match(paste(up$gene, up$timepoint), dx_key)
up$lfc_dx  <- dx$avg_log2FC[i]
up$padj_dx <- dx$p_val_adj[i]

up$kept    <- !is.na(up$padj_dx) & up$lfc_dx > LFC & up$padj_dx < PADJ
up$ambient <- up$gene %in% amb_set
up$amb_rank <- amb$rank[match(up$gene, amb$gene)]
up$group <- ifelse(up$kept, "Kept UP",
                   ifelse(up$ambient, "Lost - ambient gene", "Lost - not ambient"))
up$group <- factor(up$group, levels = c("Kept UP", "Lost - ambient gene", "Lost - not ambient"))

# Genes not tested after correction (fell below min.pct) go on a strip under the axis.
y_floor <- min(c(up$lfc_dx, -0.5), na.rm = TRUE) - 0.4
up$not_tested <- is.na(up$lfc_dx)
up$y <- ifelse(up$not_tested, y_floor, up$lfc_dx)

up$timepoint <- factor(up$timepoint, levels = c("D07", "D14"),
                       labels = c("Day 7 - BLM vs Control", "Day 14 - BLM vs Control"))

# --- Labels and per-panel summary -----------------------------------------------
lost_amb <- up[up$group == "Lost - ambient gene", ]
lost_amb <- do.call(rbind, lapply(split(lost_amb, lost_amb$timepoint),
                                  function(d) d[rank(d$amb_rank) <= N_LOST_LABELS |
                                                d$lfc_un >= BIG_LFC | d$gene %in% ALWAYS_LABEL, ]))
kept_lab <- up[up$kept & up$gene %in% KEPT_LABELS, ]
lab <- rbind(lost_amb, kept_lab)

stats <- do.call(rbind, lapply(split(up, up$timepoint), function(d) {
  k <- d[d$kept, ]
  data.frame(timepoint = d$timepoint[1],
             text = sprintf("%d of %d kept (r = %.3f)\n%d lost, %d of them ambient",
                            nrow(k), nrow(d), cor(k$lfc_un, k$lfc_dx),
                            sum(!d$kept), sum(!d$kept & d$ambient)))
}))
for (tp in levels(up$timepoint)) message(tp, ": ", stats$text[stats$timepoint == tp])

# --- Plot ----------------------------------------------------------------------
cols   <- c(`Kept UP` = "grey70", `Lost - ambient gene` = "#B7950B", `Lost - not ambient` = "#2471A3")
shapes <- c(`FALSE` = 16, `TRUE` = 6)   # open triangle = not tested after correction

p <- ggplot(up, aes(lfc_un, y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = LFC, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = y_floor + 0.25, colour = "grey85", linewidth = 0.3) +
  geom_point(data = up[up$kept, ], aes(colour = group, shape = not_tested), size = 1, alpha = 0.6) +
  geom_point(data = up[!up$kept, ], aes(colour = group, shape = not_tested), size = 1.8) +
  # Labelled kept genes: black rings on top, so their labels cannot be read as lost genes.
  geom_point(data = kept_lab, shape = 21, fill = "grey70", colour = "black", size = 2, stroke = 0.6) +
  # One layer for all lost labels so they repel each other; strip labels start lifted.
  ggrepel::geom_text_repel(data = lost_amb, aes(label = gene), size = 2.8,
                           fontface = "italic", colour = "#7D6608", max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.25,
                           nudge_y = ifelse(lost_amb$not_tested, 1.2, 0),
                           box.padding = 0.3, force = 2, seed = 1) +
  # Kept labels pushed up-left, away from the lost genes below the diagonal.
  ggrepel::geom_text_repel(data = kept_lab, aes(label = gene), size = 2.8, fontface = "bold.italic",
                           max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25,
                           nudge_x = -0.25, nudge_y = 0.9, box.padding = 0.3, seed = 2) +
  geom_text(data = stats, aes(x = -Inf, y = Inf, label = text), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.2, size = 3) +
  facet_wrap(~ timepoint) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = shapes, guide = "none") +
  annotate("text", x = Inf, y = y_floor, label = "not tested after correction",
           hjust = 1.05, vjust = -0.4, size = 2.5, colour = "grey40") +
  labs(title = "T-cell up-regulated genes before and after DecontX",
       x = "log2FC, uncorrected", y = "log2FC, DecontX-corrected") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", panel.grid.minor = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))

save_fig(p, "SuppFig_Tcell_kept_DEGs", width = 11, height = 5.8)
