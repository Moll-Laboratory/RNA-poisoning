# =============================================================================
# Script 15: GSEA terms that SURVIVE DecontX in B, T and NK cells (D14).
# =============================================================================
# Counterpart of 11_tcell_gsea_change.R: instead of the terms that change most,
# the terms significant (padj < 0.05) BOTH before and after correction - the
# lymphocyte pathway signal that is not carried by the soup.
#
# Result on the current objects: no term is significantly UP after DecontX in
# B or T cells (not even a new one); every surviving term there is DOWN
# (ribosomal translation, mitochondrial ATP synthesis / electron transport). NK
# cells keep three UP terms (humoral immune response, IL-10 production).
#
# GO is redundant ("translation at synapse / presynapse / postsynapse" share one
# leading edge), so within a cell type a term is dropped when its leading edge
# overlaps an already-kept term's by > 80% (Jaccard); the dropped names are
# printed so nothing disappears silently.
#
# Plot: one panel, a block per cell type, two bars per term (upper = uncorrected,
# lower = DecontX); bar length = NES, colour = padj (all significant by design).
# Reads data/gsea_D14.rds. Output: figures/gsea/GSEA_kept_terms_D14 (PNG 600 dpi
# + PDF) and data/gsea_kept_terms_D14.csv
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")

PADJ_CUT   <- 0.05
MAX_JACC   <- 0.8
CELL_TYPES <- c("B cells", "T cells", "NK cells")
GSEA_DIR   <- file.path(FIG_DIR, "gsea")

g <- readRDS(file.path(DATA_DIR, "gsea_D14.rds"))
t <- g$terms[!is.na(g$terms$NES_after), ]
kept <- t[t$cell_type %in% CELL_TYPES & t$padj < PADJ_CUT & t$padj_after < PADJ_CUT, ]

# --- Collapse near-identical GO terms within each cell type --------------------------
collapse <- function(d) {
  d <- d[order(d$padj_after), ]
  core <- strsplit(d$core_genes, "/")
  keep <- integer(0)
  for (i in seq_len(nrow(d))) {
    jac <- vapply(keep, function(k) length(intersect(core[[i]], core[[k]])) /
                                    length(union(core[[i]], core[[k]])), numeric(1))
    if (!length(jac) || max(jac) <= MAX_JACC) keep <- c(keep, i)
    else message(sprintf("  %-9s merged '%s' into '%s'", d$cell_type[1], d$Description[i],
                         d$Description[keep[which.max(jac)]]))
  }
  d[keep, ]
}
kept <- do.call(rbind, lapply(split(kept, kept$cell_type), collapse))
kept$direction <- ifelse(kept$NES > 0 & kept$NES_after > 0, "UP both",
                  ifelse(kept$NES < 0 & kept$NES_after < 0, "DOWN both", "flipped"))
print(table(kept$cell_type, kept$direction))

# --- Long format -----------------------------------------------------------------------
lab <- function(x) { x <- paste0(toupper(substr(x, 1, 1)), substring(x, 2))
                     vapply(strwrap(x, 46, simplify = FALSE), paste, "", collapse = "\n") }
kept$label <- lab(kept$Description)
# Within each cell type: UP terms on top, then by NES (most negative last).
kept <- kept[order(match(kept$cell_type, CELL_TYPES), -kept$NES), ]
kept$key <- factor(paste(kept$cell_type, kept$label, sep = "|"),
                   levels = rev(paste(kept$cell_type, kept$label, sep = "|")))
long <- rbind(data.frame(key = kept$key, cell_type = kept$cell_type, arm = "Uncorrected",
                         NES = kept$NES, padj = kept$padj),
              data.frame(key = kept$key, cell_type = kept$cell_type, arm = "DecontX",
                         NES = kept$NES_after, padj = kept$padj_after))
long$arm       <- factor(long$arm, levels = c("DecontX", "Uncorrected"))   # Uncorrected = upper bar
long$cell_type <- factor(long$cell_type, levels = CELL_TYPES)
long$padj_fill <- pmax(long$padj, 1e-12)

# Subtitle line from the data, so it stays true if the objects are regenerated.
n_up <- sapply(CELL_TYPES, function(ct) sum(kept$cell_type == ct & kept$direction == "UP both"))
up_line <- paste(sprintf("%s: %d UP", CELL_TYPES, n_up), collapse = "; ")

dodge <- position_dodge(width = 0.82)
p <- ggplot(long, aes(NES, key, fill = padj_fill, group = arm)) +
  geom_col(position = dodge, width = 0.78, colour = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  facet_grid(cell_type ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = function(x) sub("^.*[|]", "", x)) +
  scale_fill_gradient(low = "#67000D", high = "#FCBBA1", trans = "log10",
                      limits = c(1e-12, PADJ_CUT), breaks = c(1e-12, 1e-8, 1e-4, PADJ_CUT),
                      labels = c("<1e-12", "1e-8", "1e-4", "0.05"), name = "padj",
                      guide = guide_colourbar(reverse = TRUE, frame.colour = "black",
                                              ticks.colour = "black")) +
  scale_x_continuous(expand = expansion(mult = 0.05)) +
  labs(title = "GO BP terms that survive DecontX (Day 14 vs Control)",
       subtitle = paste0("Significant before AND after correction; per term: upper bar = uncorrected, ",
                         "lower bar = RNA-corrected (DecontX)\n",
                         "Surviving UP terms - ", up_line,
                         ". Near-identical GO terms collapsed (leading-edge overlap > 80%)"),
       x = "Normalised enrichment score (NES)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
        plot.subtitle = element_text(hjust = 0.5, colour = "grey30", size = 8.5),
        axis.text = element_text(colour = "black"),
        axis.text.y = element_text(size = 8.5, lineheight = 0.9),
        strip.placement = "outside",
        strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.4),
        strip.text.y.left = element_text(face = "bold", angle = 90, size = 10),
        panel.spacing = unit(0.6, "lines"),
        legend.key.height = unit(1, "cm"), legend.key.width = unit(0.35, "cm"),
        legend.title = element_text(face = "bold"))

dir.create(GSEA_DIR, showWarnings = FALSE)
for (ext in c("png", "pdf"))
  ggsave(file.path(GSEA_DIR, paste0("GSEA_kept_terms_D14.", ext)), p,
         width = 9, height = 1.6 + 0.42 * nrow(kept), dpi = 600, bg = "white")
write.csv(kept[, c("cell_type", "ID", "Description", "direction", "NES", "padj",
                   "NES_after", "padj_after", "core_size", "core_ambient", "core_genes")],
          file.path(DATA_DIR, "gsea_kept_terms_D14.csv"), row.names = FALSE)
message("Saved figures/gsea/GSEA_kept_terms_D14 (PNG 600 dpi + PDF) + data/gsea_kept_terms_D14.csv")
