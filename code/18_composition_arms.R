# =============================================================================
# Script 18: Cell-type composition per correction arm (BLM), alluvial bars.
# =============================================================================
# For the merged Fig 1 + SoupX supplement: the composition plot of
# code_all/02_cell_proportions.R, drawn for the DecontX arm and the SoupX arm
# side by side. The bars are each arm's own SingleR labels; correction moves
# counts, not cells, so the two should be near-identical - any difference is the
# annotation of the corrected objects (e.g. SoupX calls a few Epithelial cells).
# Same computation and drawing as everywhere: composition() / alluvial_plot()
# in code_all/datasets.R (mean of per-sample shares, black-contoured blocks).
# Output: figures/Composition_DecontX_SoupX (PNG 600 dpi + PDF) and each panel.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")   # composition(), alluvial_plot()
sty <- style_of("BLM")                                             # BLM colours and labels
FIG_OUT <- file.path(BASE_DIR, "figures")

ARMS <- c(DecontX = "decontx", SoupX = "soupx")
cells <- lapply(ARMS, function(a) {
  d <- cache("BLM", paste0("cells_", a, ".rds"))
  d$sample    <- d$sample_id
  d$condition <- factor(as.character(d$condition), levels = names(sty$CONDITION_COLOURS))
  d
})
ct_levels <- do.call(sty$ct_levels_for, unname(cells))   # one level set: legends match

comp <- lapply(cells, composition, ct_levels = ct_levels)
panels <- Map(function(cmp, lab) alluvial_plot(cmp$mean_prop, sty$CT_COLOURS, sty$CONDITION_LABELS, lab),
              comp, names(ARMS))

# How different are the two arms? Max absolute difference in mean share.
m <- merge(comp$DecontX$mean_prop, comp$SoupX$mean_prop, by = c("condition", "cell_type"),
           all = TRUE, suffixes = c("_decontx", "_soupx"))
m[is.na(m)] <- 0
m$diff <- 100 * (m$prop_soupx - m$prop_decontx)
message(sprintf("Largest DecontX vs SoupX difference in share: %.1f points (%s, %s)",
                max(abs(m$diff)), m$cell_type[which.max(abs(m$diff))], m$condition[which.max(abs(m$diff))]))

fig <- wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect")
for (ext in c("png", "pdf"))
  ggsave(file.path(FIG_OUT, paste0("Composition_DecontX_SoupX.", ext)), fig,
         width = 10, height = 5.2, dpi = 600, bg = "white")
for (a in names(panels))
  ggsave(file.path(FIG_OUT, paste0("Composition_", a, ".png")), panels[[a]],
         width = 5.5, height = 5, dpi = 600, bg = "white")
message("Saved figures/Composition_DecontX_SoupX (PNG 600 dpi + PDF) and one PNG per arm")
