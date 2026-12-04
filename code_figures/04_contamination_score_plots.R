# =============================================================================
# code_figures / 04: extra versions of the Contamination score panel (n / j).
# =============================================================================
# The figure panel itself is built in 01_build_figure.R (score_panel(), top 50
# soup genes). Run this AFTER 01 (01 clears panels/). TOP=0 -> all calls, TOP=50
# (default) -> top 50 soup genes. Per dataset:
#   <l>_ContaminationScore<sfx>          UMAP all cells | box plots (disease)
#   <l>_ContaminationScore_<D><sfx>      UMAP disease cells only | box plots
#   <l>_ContaminationScore_split<sfx>    score UMAP split by condition (same scale)
# Functions and colour rules: v2_style.R ("Contamination module score").
# =============================================================================

HERE <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
HERE <- if (is.na(HERE)) "code_figures" else dirname(normalizePath(HERE))
source(file.path(HERE, "v2_style.R"))
LET <- c(BLM = "n", LPS = "j", Human = "n")
if (nzchar(Sys.getenv("DS"))) LET <- LET[Sys.getenv("DS")]   # DS=<name>: one dataset only
TOP <- as.integer(Sys.getenv("TOP", "50"))
SUFFIX <- if (TOP > 0) paste0("_top", TOP) else "_allcalls"

previews <- list()
for (ds in names(LET)) {
  cfg <- load_dataset(ds)
  sf <- score_frame(cfg, ds, TOP); d <- sf$d
  lo <- quantile(d$score, 0.5); cap <- quantile(d$score, 0.99)
  pan <- file.path(V2, cfg$fig, "panels")

  m <- aggregate(score ~ cell_type + condition, d, median)
  w <- reshape(m, idvar = "cell_type", timevar = "condition", direction = "wide")
  names(w) <- sub("^score[.]", "", names(w))
  w <- w[order(-w[[SCORE_DISEASE[[ds]]]]), ]
  message(sprintf("\n%s: %d genes; median score per cell type and condition:", ds, sf$n_genes))
  print(format(w, digits = 2), row.names = FALSE)

  p <- score_panel(cfg, ds, TOP)
  save_panel(p, pan, paste0(LET[[ds]], "_ContaminationScore", SUFFIX), 90, 48)
  save_panel(score_panel(cfg, ds, TOP, umap_disease_only = TRUE), pan,
             paste0(LET[[ds]], "_ContaminationScore_", cfg$cond_short[[SCORE_DISEASE[[ds]]]], SUFFIX), 90, 48)
  conds <- names(cfg$cond_short)
  split <- wrap_plots(lapply(conds, function(cd) score_umap(d[d$condition == cd, ], cap, cfg$cond_short[[cd]], lo)),
                      nrow = 1) + plot_layout(guides = "collect")
  save_panel(split, pan, paste0(LET[[ds]], "_ContaminationScore_split", SUFFIX), 45 * length(conds), 45)
  previews[[ds]] <- wrap_elements(full = p) + labs(tag = ds) +
    theme(plot.tag = element_text(size = 8, face = "bold"))
}
if (length(LET) > 1) ggsave(file.path(V2, paste0("Panel_n_contamination_score_preview", SUFFIX, ".png")), wrap_plots(previews, nrow = 1),
       width = 270 * MM, height = 48 * MM, dpi = DPI, bg = "white")
message("\nSaved panels and preview")
