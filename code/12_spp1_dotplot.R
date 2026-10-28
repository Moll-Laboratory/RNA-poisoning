# =============================================================================
# Script 12: Spp1 dot plot across all cell types, Uncorrected | DecontX | SoupX (BLM).
# =============================================================================
# One dot per cell type x condition, one panel per arm:
#   size   = % of cells with any Spp1 (value > 0)
#   colour = mean Spp1 expression (SCT log-normalised, zeros included),
#            grey at zero -> dark red, ONE scale shared by all panels so the
#            before/after colours are directly comparable.
# Colour cap (Biel, 2026-10-25): the scale is fixed at 0 - 1.5 and anything above
# is drawn at the maximum red (squished; legend top reads ">=1.5"). The genuine
# Spp1 source - macrophages - should be the darkest red in every arm; DecontX
# also strips some real Spp1 from macrophages (the over-correction noted in
# CLAUDE.md), and an uncapped scale made the corrected source look weak.
# Conditions stay separate (Control, Day 7, Day 14) because the Spp1 soup is a
# fibrotic-peak effect: pooling them would dilute exactly the signal shown.
# Cell types are each arm's own SingleR labels, in the manuscript order; a cell
# type absent from one arm simply has no dots there.
# Reads the 03 caches only. Output: figures/Spp1_dotplot (PNG 600 dpi + PDF) + .csv
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")

GENE <- "Spp1"
ARMS <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
MIN_CELLS <- 20   # a dot from fewer cells is noise; such groups are left blank
CAP       <- 1.5  # colour-scale maximum (see header)

cells <- lapply(ARMS, function(a) readRDS(file.path(CACHE_DIR, paste0("cells_", a, ".rds"))))
ct_all <- do.call(ct_levels_for, unname(cells))

dots <- do.call(rbind, lapply(names(ARMS), function(arm) {
  d <- cells[[arm]]
  g <- split(d[[GENE]], list(d$cell_type, d$condition), drop = TRUE)
  key <- do.call(rbind, strsplit(names(g), ".", fixed = TRUE))
  data.frame(arm = arm, cell_type = key[, 1], condition = key[, 2],
             n_cells = lengths(g),
             pct = 100 * vapply(g, function(x) mean(x > 0), 0),
             avg = vapply(g, mean, 0), row.names = NULL)
}))
dots <- dots[dots$n_cells >= MIN_CELLS, ]
dots$arm       <- factor(dots$arm, levels = names(ARMS))
dots$condition <- factor(dots$condition, levels = names(CONDITION_COLOURS))
dots$cell_type <- factor(dots$cell_type, levels = rev(ct_all))

message(sprintf("Colour cap %.1f; groups above it (drawn at max red): %s", CAP,
                paste(with(dots[dots$avg > CAP, ], sprintf("%s %s %s (%.2f)", arm, cell_type, condition, avg)),
                      collapse = "; ")))

# Grey at zero rising through the project's gene gradient to dark red.
p <- ggplot(dots, aes(condition, cell_type)) +
  geom_point(aes(size = pct, fill = avg), shape = 21, colour = "black", stroke = 0.3) +
  facet_wrap(~arm, nrow = 1) +
  scale_fill_gradientn(colours = GENE_GRADIENT, limits = c(0, CAP), oob = scales::squish,
                       breaks = c(0, 0.5, 1, CAP), labels = c("0.0", "0.5", "1.0", "\u22651.5"),
                       name = "Mean\nexpression",
                       guide = guide_colourbar(frame.colour = "black", ticks.colour = "black",
                                               order = 1)) +
  scale_size_area(max_size = 7, limits = c(0, 100), breaks = c(5, 25, 50, 75),
                  name = "% cells\nexpressing", guide = guide_legend(order = 2)) +
  scale_x_discrete(labels = CONDITION_LABELS) +
  labs(title = expression(bold(paste(italic("Spp1"), " expression by cell type, before and after correction"))),
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        panel.border = element_rect(colour = "black", linewidth = 0.5),
        strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.5),
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1.2, "lines"),
        legend.title = element_text(face = "bold", size = 9),
        legend.key.height = unit(0.8, "cm"))

for (ext in c("png", "pdf"))
  ggsave(file.path(FIG_DIR, paste0("Spp1_dotplot.", ext)), p,
         width = 11, height = 6.5, dpi = 600, bg = "white")
write.csv(dots, file.path(DATA_DIR, "spp1_dotplot.csv"), row.names = FALSE)
print(dots[dots$condition == "Day14_BLM", c("arm", "cell_type", "n_cells", "pct", "avg")],
      row.names = FALSE, digits = 2)
message("Saved figures/Spp1_dotplot (PNG 600 dpi + PDF) + data/spp1_dotplot.csv")
