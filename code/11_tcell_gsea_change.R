# =============================================================================
# Script 11: T-cell GO BP terms that change most with DecontX (GSEA, D14).
# =============================================================================
# Reads the GSEA run by 07_gsea.R (D14 vs Control, full ranked gene list, both
# arms, every GO BP term kept) and asks: which terms move the most between the
# uncorrected and the DecontX-corrected T-cell ranking?
#
#   change = NES(DecontX) - NES(uncorrected)
# Candidates: terms SIGNIFICANT IN THE UNCORRECTED ARM (padj < 0.05) and tested
# in both - i.e. what a standard, uncorrected analysis would have reported.
# Ranked by |change|. GO terms are heavily redundant, so a term is skipped when
# its leading edge overlaps a higher-ranked term's by > 60% (Jaccard) - otherwise
# the top 20 is five copies of the same few genes.
#
# Plot: one panel, two bars per term (upper = uncorrected, lower = DecontX, with
# an arm key); bar length = NES. Colour encodes padj ONLY for
# significant bars (light to dark red, log scale shared by both panels); a bar
# that is not significant (padj >= 0.05) is plain grey, so "not significant" can
# never be confused with a colour on the scale. Terms ordered by change.
# Output: figures/gsea/GSEA_Tcells_change_D14 (PNG 600 dpi + PDF) + .csv
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")

CELL_TYPE <- "T cells"
N_TERMS   <- 20
MAX_JACC  <- 0.6
PADJ_CUT  <- 0.05
GSEA_DIR  <- file.path(FIG_DIR, "gsea")

g <- readRDS(file.path(DATA_DIR, "gsea_D14.rds"))
t <- g$terms[g$terms$cell_type == CELL_TYPE & !is.na(g$terms$NES_after), ]
t <- t[t$padj < PADJ_CUT, ]
t$change <- t$NES_after - t$NES
t <- t[order(-abs(t$change)), ]
message(sprintf("%s: %d terms significant before correction; %d of them still significant after",
                CELL_TYPE, nrow(t), sum(t$padj_after < PADJ_CUT)))

# --- Greedy redundancy filter on leading-edge genes --------------------------------
core <- strsplit(t$core_genes, "/")
keep <- integer(0)
for (i in seq_len(nrow(t))) {
  jac <- vapply(keep, function(k) length(intersect(core[[i]], core[[k]])) /
                                  length(union(core[[i]], core[[k]])), numeric(1))
  if (!length(jac) || max(jac) <= MAX_JACC) keep <- c(keep, i)
  if (length(keep) == N_TERMS) break
}
top <- t[keep, ]
print(data.frame(term = substr(top$Description, 1, 50), NES_before = round(top$NES, 2),
                 padj_before = signif(top$padj, 2), NES_after = round(top$NES_after, 2),
                 padj_after = signif(top$padj_after, 2), change = round(top$change, 2),
                 ambient_core = paste0(top$core_ambient, "/", top$core_size)), row.names = FALSE)

# --- Long format for the two panels ---------------------------------------------------
lab <- function(x) { x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
                     vapply(strwrap(x, 48, simplify = FALSE), paste, "", collapse = "\n") }
top$label <- factor(lab(top$Description), levels = rev(lab(top$Description[order(top$change)])))
long <- rbind(data.frame(label = top$label, arm = "Uncorrected", NES = top$NES,       padj = top$padj),
              data.frame(label = top$label, arm = "DecontX",     NES = top$NES_after, padj = top$padj_after))
# Level order puts DecontX first: horizontal dodge draws the first level lowest,
# so Uncorrected ends up as the upper bar of each pair.
long$arm  <- factor(long$arm, levels = c("DecontX", "Uncorrected"))
# Significant bars carry their padj (floored at 1e-6 so one extreme term does not
# stretch the scale); non-significant bars get NA, which the scale draws grey.
long$padj_sig <- ifelse(long$padj < PADJ_CUT, pmax(long$padj, 1e-6), NA)

# Both arms in one panel: bars dodged within each term, uncorrected on top.
dodge <- position_dodge(width = 0.82)

# Arm legend (Biel's request): red = uncorrected, grey = RNA-corrected. That holds
# only because every shown term is significant before and none after correction;
# if a corrected bar is ever significant it is red too, and the key says so.
any_sig_after <- any(top$padj_after < PADJ_CUT)
if (any_sig_after) message("NOTE: some DecontX bars are significant - the arm key is reworded")
arm_key <- data.frame(NES = 0, label = top$label[1],
                      key = factor(c("Uncorrected", "RNA-corrected (DecontX)"),
                                   levels = c("Uncorrected", "RNA-corrected (DecontX)")))
arm_labels <- c("Uncorrected",
                if (any_sig_after) "RNA-corrected (DecontX)\n(grey = n.s.)" else "RNA-corrected (DecontX)")

p <- ggplot(long, aes(NES, label, fill = padj_sig, group = arm)) +
  geom_col(position = dodge, width = 0.78, colour = "black", linewidth = 0.25) +
  # Invisible points whose only job is to draw the arm key.
  geom_point(data = arm_key, aes(NES, label, shape = key), inherit.aes = FALSE, alpha = 0) +
  scale_shape_manual(values = c(22, 22), labels = arm_labels, name = NULL,
                     guide = guide_legend(order = 1, override.aes = list(
                       alpha = 1, size = 5, fill = c("#D6604D", "grey85"), colour = "black"))) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  # Darker = more significant: the smallest padj (low end) gets the darkest red.
  scale_fill_gradient(low = "#67000D", high = "#FCBBA1", na.value = "grey85",
                      trans = "log10", limits = c(1e-6, PADJ_CUT),
                      breaks = c(1e-6, 1e-4, 1e-2, PADJ_CUT),
                      labels = c("<1e-6", "1e-4", "0.01", "0.05"),
                      name = "padj\n(significant)",
                      guide = guide_colourbar(order = 2, reverse = TRUE, frame.colour = "black",
                                              ticks.colour = "black")) +
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  labs(title = "T cells, Day 14 vs Control: GO BP terms that change most with DecontX",
       subtitle = paste0("Terms significant before correction (padj < 0.05); GSEA on the full ranked gene list\n",
                         "Per term: upper bar = uncorrected, lower bar = RNA-corrected (DecontX)\n",
                         "Ordered by NES change, largest loss on top; grey = not significant (padj ≥ 0.05)"),
       x = "Normalised enrichment score (NES)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey30", size = 9),
        axis.text = element_text(colour = "black"),
        axis.text.y = element_text(size = 8.5, lineheight = 0.9),
        legend.key.height = unit(1.1, "cm"), legend.key.width = unit(0.35, "cm"),
        legend.title = element_text(face = "bold"))

dir.create(GSEA_DIR, showWarnings = FALSE)
for (ext in c("png", "pdf"))
  ggsave(file.path(GSEA_DIR, paste0("GSEA_Tcells_change_D14.", ext)), p,
         width = 8.5, height = 10, dpi = 600, bg = "white")
write.csv(top[, c("ID", "Description", "setSize", "NES", "padj", "NES_after", "padj_after",
                  "change", "core_size", "core_ambient", "core_genes")],
          file.path(DATA_DIR, "gsea_Tcells_change_D14.csv"), row.names = FALSE)
message("Saved figures/gsea/GSEA_Tcells_change_D14 (PNG 600 dpi + PDF) + data/gsea_Tcells_change_D14.csv")
