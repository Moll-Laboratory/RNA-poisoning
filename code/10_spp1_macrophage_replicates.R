# =============================================================================
# Script 10: Spp1 fold change in macrophages, per biological replicate (BLM).
# =============================================================================
# Question: how much does Spp1 rise in macrophages with bleomycin, mouse by
# mouse, and how much of that survives ambient correction?
#
# Per sample: mean Spp1 per macrophage = mean of expm1(SCT log-normalised value)
# over every macrophage in that sample (zeros included), i.e. on the corrected-UMI
# scale. Fold change = that mean / the mean of the three Control samples, so the
# Control dots scatter around 1. Bars = mean of replicates, error bars = SEM,
# dots = individual mice (n = 3 per group).
# Test: Welch t-test on log2(per-sample mean) vs Control - the mouse is the unit,
# not the cell, so the p-value is honest about n = 3.
#
# One panel per arm (uncorrected / DecontX / SoupX). Macrophages are the arm's own
# SingleR label. Reads the 03 caches only.
# Output: figures/Spp1_macrophage_FC (PNG 600 dpi + PDF) and data/spp1_macrophage_FC.csv
# =============================================================================

source("E:/solo-project-rna-contamination/code/figure_style.R")

GENE      <- "Spp1"
CELL_TYPE <- "Macrophages"
ARMS      <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")

# --- Per-sample mean expression -------------------------------------------------
per_sample <- do.call(rbind, lapply(names(ARMS), function(arm) {
  cells <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARMS[[arm]], ".rds")))
  mac   <- cells[cells$cell_type == CELL_TYPE, ]
  s <- aggregate(list(mean_expr = expm1(mac[[GENE]])),
                 by = list(sample_id = mac$sample_id, condition = mac$condition), FUN = mean)
  s$n_macrophages <- as.vector(table(mac$sample_id)[s$sample_id])
  s$arm <- arm
  s$fold_change <- s$mean_expr / mean(s$mean_expr[s$condition == "Control"])
  s
}))
per_sample$arm       <- factor(per_sample$arm, levels = names(ARMS))
per_sample$condition <- factor(per_sample$condition, levels = names(CONDITION_COLOURS))

# --- Welch t-test vs Control, per arm and timepoint -----------------------------------
stats <- do.call(rbind, lapply(split(per_sample, per_sample$arm), function(d) {
  ctrl <- log2(d$mean_expr[d$condition == "Control"])
  do.call(rbind, lapply(setdiff(levels(d$condition), "Control"), function(cn) {
    x <- log2(d$mean_expr[d$condition == cn])
    data.frame(arm = d$arm[1], condition = cn,
               mean_fold_change = round(mean(d$fold_change[d$condition == cn]), 2),
               p = t.test(x, ctrl)$p.value)
  }))
}))
stats$label <- ifelse(stats$p < 0.001, "***", ifelse(stats$p < 0.01, "**",
               ifelse(stats$p < 0.05, "*", "ns")))
stats$condition <- factor(stats$condition, levels = levels(per_sample$condition))
stats$y <- sapply(seq_len(nrow(stats)), function(i) {
  d <- per_sample[per_sample$arm == stats$arm[i] & per_sample$condition == stats$condition[i], ]
  1.08 * max(d$fold_change)
})
print(stats[, c("arm", "condition", "mean_fold_change", "p")], row.names = FALSE)

# --- Plot ---------------------------------------------------------------------------
summ <- aggregate(fold_change ~ arm + condition, per_sample,
                  function(x) c(mean = mean(x), sem = sd(x) / sqrt(length(x))))
summ <- data.frame(summ[, 1:2], mean = summ$fold_change[, "mean"], sem = summ$fold_change[, "sem"])

p <- ggplot(summ, aes(condition, mean)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_col(aes(fill = condition), width = 0.65, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem), width = 0.2, linewidth = 0.4) +
  geom_point(data = per_sample, aes(y = fold_change), shape = 21, fill = "white", colour = "black",
             size = 2.2, stroke = 0.6, position = position_jitter(width = 0.1, seed = 1)) +
  geom_text(data = stats, aes(y = y, label = label), size = 3.6, vjust = 0) +
  facet_wrap(~arm, nrow = 1) +
  scale_fill_manual(values = CONDITION_COLOURS, guide = "none") +
  scale_x_discrete(labels = CONDITION_LABELS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), limits = c(0, NA)) +
  labs(title = expression(bold(paste(italic("Spp1"), " in macrophages, per mouse"))),
       x = NULL, y = expression(paste(italic("Spp1"), " fold change vs Control"))) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1.2, "lines"))

for (ext in c("png", "pdf"))
  ggsave(file.path(FIG_DIR, paste0("Spp1_macrophage_FC.", ext)), p,
         width = 8.5, height = 4.5, dpi = 600, bg = "white")
write.csv(per_sample, file.path(DATA_DIR, "spp1_macrophage_FC.csv"), row.names = FALSE)
message("Saved figures/Spp1_macrophage_FC (PNG 600 dpi + PDF) and data/spp1_macrophage_FC.csv")
