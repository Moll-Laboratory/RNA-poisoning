# =============================================================================
# Shared figure style for 05_figures.R and 05b_supp_figures.R (mouse).
# Sourced, never run on its own.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data")
CACHE_DIR <- file.path(DATA_DIR, "cache")
FIG_DIR   <- file.path(BASE_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

SPECIES    <- "mouse"
FOCUS_GENE <- "Spp1"   # the false-DEG poster child, shown on UMAPs and violins

# Figure numbers (2026-10-25): mouse Fig1, SuppFig1-3, LPS SuppFig4, T/B/NK GSEA SuppFig5 (code/20), then human Fig2, SuppFig6-9.
FIG_NAMES <- c(decontx = "Fig1", soupx = "SuppFig1")
SUPP_QC   <- "SuppFig2"   # marker dot plots + violin
SUPP_UMAP <- "SuppFig3"   # focus gene, uncorrected / DecontX / SoupX

# The SoupX arm was rerun floor-free with the doublet removal (2026-10), so the old
# rho-floor caveat no longer applies; NULL keeps it off every caption.
SOUPX_CAVEAT <- NULL

# Consistent lineage order everywhere, immune first, sorting impurities last.
CT_ORDER <- c("B cells", "T cells", "NKT", "NK cells", "Monocytes", "Macrophages",
              "DC", "Neutrophils", "Basophils", "Endothelial cells", "Epithelial cells",
              "Fibroblasts")

# Hand-picked categorical colours (Trubetskoy's 20 distinct colours): every cell type
# gets its own hue family, so no two lineages are shades of the same blue or green.
# ILC appears only in the uncorrected arm, Epithelial cells only in SoupX.
CT_COLOURS <- c(`B cells` = "#f032e6", `T cells` = "#4363d8", NKT = "#f58231",
                `NK cells` = "#911eb4", Monocytes = "#3cb44b", Macrophages = "#e6194B",
                DC = "#9A6324", Neutrophils = "#42d4f4", Basophils = "#000000",
                `Endothelial cells` = "#808000", `Epithelial cells` = "#469990",
                Fibroblasts = "#a9a9a9", ILC = "#ffe119")

CONDITION_COLOURS <- c(Control = "#27AE60", Day7_BLM = "#2E86C1", Day14_BLM = "#C0392B")
CONDITION_LABELS  <- c(Control = "Control", Day7_BLM = "Day 7 - BLM", Day14_BLM = "Day 14 - BLM")

BEFORE_COL <- "#C0392B"   # red  = uncorrected
AFTER_COL  <- "#2471A3"   # blue = corrected
GENE_GRADIENT <- c("grey88", "#F5B7B1", "#CB4335", "#7B241C")   # grey at zero -> dark red

# Bottom-of-figure label, so a reviewer can tell the figures apart at a glance.
fig_label <- function(name)
  sub("^SuppFig", "Supplementary Figure ", sub("^Fig", "Figure ", name))

# Cell-type levels over every arm passed in, so no arm's cells turn into NA.
ct_levels_for <- function(...) {
  all_ct <- unique(unlist(lapply(list(...), function(d) as.character(d$cell_type))))
  c(intersect(CT_ORDER, all_ct), setdiff(all_ct, CT_ORDER))
}

# --- Output canvas and text scale ---------------------------------------------
# A4=1 in the environment switches every numbered figure to an exact A4 portrait
# page (8.27 x 11.69 in = 210 x 297 mm), written to final-figures/ as <name>_A4:
#   A4=1 Rscript code/05_figures.R
#
# Why this needs more than a smaller ggsave(). The default canvas is 15 x 15.5 in
# (aspect 0.97) and A4 portrait is 0.71, so the same panel grid cannot be rescaled
# into it without distortion - in A4 mode the 05 scripts give each volcano pair its
# own full-width row instead. And ggplot sizes are absolute points, so shrinking the
# canvas on its own would leave 10 pt text on panels of half the width, which then
# collide; SZ carries the sizes that suit each canvas.
A4     <- nzchar(Sys.getenv("A4"))
A4_W   <- 8.27
A4_H   <- 11.69
A4_DIR <- file.path(BASE_DIR, "final-figures")
if (A4) dir.create(A4_DIR, recursive = TRUE, showWarnings = FALSE)

# The non-A4 column is what the approved figures in figures*/ were drawn with:
# changing those numbers silently rewrites the manuscript figures.
SZ <- if (A4) {
  list(umap_base = 7.5, panel_base = 7.5, title = 12, caption = 9, tag = 10,
       panel_title = 8.5, box_title = 7.5, enrich_title = 8.5,
       pt = 0.09, key_pt = 1.6, key_size = 0.26, enrich_key = 0.24,
       volc_pt = 0.35, volc_hit = 0.75, volc_lab = 1.1,
       gene_lab = 2.1, term_lab = 2, dot_max = 2.8)
} else {
  list(umap_base = 10, panel_base = 9, title = 18, caption = 12, tag = 13,
       panel_title = 11, box_title = 9, enrich_title = 11,
       pt = 0.15, key_pt = 2.5, key_size = 0.4, enrich_key = 0.35,
       volc_pt = 0.5, volc_hit = 1.1, volc_lab = 1.6,
       gene_lab = 3, term_lab = 2.8, dot_max = 4)
}

# Rasterise the point layers inside the PDF, leaving text, lines and axes vector.
# The UMAPs and volcanoes carry ~300k circles between them, and that - not the page
# size - is what made the old 5-8 MB PDFs slow to open.
rast <- function(p)
  if (A4 && requireNamespace("ggrastr", quietly = TRUE))
    ggrastr::rasterise(p, layers = "Point", dpi = 450) else p

# In A4 mode the name gains _A4, the file goes to final-figures/ and the canvas is
# one A4 page. `a4_h` lets a short figure (a single UMAP row) keep A4 width but its
# own height, so it inserts and prints 1:1 instead of being padded with blank page.
save_fig <- function(plot, name, width, height, dir = FIG_DIR,
                     a4_w = A4_W, a4_h = A4_H) {
  if (A4) {
    name   <- paste0(name, "_A4")
    dir    <- A4_DIR
    width  <- a4_w
    height <- a4_h
  }
  for (ext in c("pdf", "png"))
    ggsave(file.path(dir, paste0(name, ".", ext)), plot, width = width, height = height,
           dpi = 300, bg = "white", limitsize = FALSE)
  message("  saved ", name, " (PDF + PNG, ", width, " x ", height, " in)")
}

# --- Figure folders for re-layout ------------------------------------------------
# final-figures/<Figure 1 | SupFig 3 | ...>/ holds the assembled figure plus every
# panel on its own, PNG only at 600 dpi, for editing in Affinity Designer or
# Photoshop. Panels use the default (non-A4) text scale, so A4 mode skips this.
FOLDER_DPI <- 600
fig_folder <- function(name)
  file.path(BASE_DIR, "final-figures", sub("^SuppFig", "SupFig ", sub("^Fig", "Figure ", name)))

# One panel and the size it is saved at on its own.
panel <- function(plot, width, height) list(plot = plot, width = width, height = height)

# full = the assembled patchwork; panels = named list of panel() entries, each
# written as <name>_<panel name>.png.
save_figure_folder <- function(full, panels, name, width, height) {
  if (A4) return(invisible(NULL))
  dir <- fig_folder(name)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(name, "_full.png")), full, width = width, height = height,
         dpi = FOLDER_DPI, bg = "white", limitsize = FALSE)
  for (p in names(panels))
    ggsave(file.path(dir, paste0(name, "_", p, ".png")), panels[[p]]$plot,
           width = panels[[p]]$width, height = panels[[p]]$height,
           dpi = FOLDER_DPI, bg = "white", limitsize = FALSE)
  message("  saved folder ", basename(dir), "/ (full figure + ", length(panels),
          " panels, PNG ", FOLDER_DPI, " dpi)")
}

# UMAPs sit in a closed box rather than on x/y axis lines.
theme_umap <- function() {
  theme_bw(base_size = SZ$umap_base) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          plot.title = element_text(hjust = 0.5),
          legend.key.size = unit(SZ$key_size, "cm"))
}

# Categorical UMAP, legend underneath. Pass `levels` to force every panel to carry
# the same legend (patchwork then collects them into one).
umap_plot <- function(df, colour_by, palette = NULL, legend_rows = 1, title = NULL,
                      levels = NULL, labels = waiver()) {
  if (!is.null(levels)) df[[colour_by]] <- factor(df[[colour_by]], levels = levels)
  rast(
    ggplot(df[sample(nrow(df)), ], aes(UMAP_1, UMAP_2, colour = .data[[colour_by]])) +
      geom_point(size = SZ$pt, alpha = 0.7, show.legend = TRUE) +   # keys even for types absent from this arm
      scale_colour_manual(values = palette, labels = labels, drop = FALSE, name = NULL) +
      labs(title = title, x = "UMAP 1", y = "UMAP 2") +
      guides(colour = guide_legend(nrow = legend_rows,
                                   override.aes = list(size = SZ$key_pt, alpha = 1))) +
      theme_umap() +
      theme(legend.position = "bottom"))
}

# Continuous UMAP of one gene: grey at zero rising to dark red, expressing cells on top.
# Pass the same `limit` to panels that should share one colour scale.
gene_umap <- function(df, gene, title = NULL, limit = max(df[[gene]])) {
  rast(
    ggplot(df[order(df[[gene]]), ], aes(UMAP_1, UMAP_2, colour = .data[[gene]])) +
      geom_point(size = SZ$pt) +
      scale_colour_gradientn(colours = GENE_GRADIENT, limits = c(0, limit), name = gene) +
      labs(title = title, x = "UMAP 1", y = "UMAP 2") +
      theme_umap() +
      theme(legend.title = element_text(face = "italic")))
}

# Split a before | after volcano pair into its two volcanoes, for the figure
# folder: named <prefix>1_<type>_uncorrected and <prefix>2_<type>_corrected.
pair_panels <- function(pair, prefix, ct, width = 4.6, height = 4.3) {
  if (is.null(pair) || !inherits(pair, "patchwork")) return(list())
  slug <- gsub("[^A-Za-z0-9]+", "_", ct)
  setNames(list(panel(pair[[1]], width, height), panel(pair[[2]], width, height)),
           paste0(prefix, 1:2, "_", slug, c("_uncorrected", "_corrected")))
}
