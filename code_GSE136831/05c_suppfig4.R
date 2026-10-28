# =============================================================================
# Script 05c (GSE136831): Supp Fig 4 - SPP1 and CCL18 in the IPF Cell Atlas.
# =============================================================================
#   A  SPP1 per cell type, Control vs IPF
#   B  CCL18 per cell type, Control vs IPF
#
# Both panels wrap PNGs exported from the IPF Cell Atlas web tool rather than
# being plotted from counts - this is the preliminary observation that motivated
# the re-analysis, not an output of this pipeline. Stacked rather than side by
# side so the (long, rotated, identical) cell-type labels stay readable and the
# two genes line up cell type by cell type.
#
# Uses the human figure_style.R only for its caption and tag styling, so the
# figure numbering and fonts match the rest of the supplementary set.
#
# NOTE: the sources are 1204 x 875 px, so at this print width the panels sit at
# roughly 110 dpi regardless of the dpi passed to save_fig - re-export larger
# from the atlas if the panels need to be print-sharp.
# =============================================================================

source(file.path("E:/solo-project-rna-contamination",
                 "code_GSE136831", "figure_style.R"))

suppressPackageStartupMessages({
  library(png)
  library(grid)
})

SUPP_ATLAS <- "SuppFig6"
PANELS <- c(SPP1  = "spp1-rosas-kamisnki.png",
            CCL18 = "ccl18-human-cell-types.png")

# Both width and height left NULL so each raster keeps its native aspect ratio
# and is scaled to fit, instead of being stretched to the panel box.
read_panel <- function(file) {
  path <- file.path(BASE_DIR, file)
  stopifnot(file.exists(path))
  img <- readPNG(path)
  message(sprintf("  %-28s %d x %d px", file, dim(img)[2], dim(img)[1]))
  wrap_elements(full = rasterGrob(img, interpolate = TRUE))
}

message("Source images:")
panels <- lapply(PANELS, read_panel)

# Same tag and caption treatment as SuppFig8/9: bold A/B, bold figure number below.
supp_atlas <- wrap_plots(panels, ncol = 1) +
  plot_annotation(tag_levels = "A", caption = fig_label(SUPP_ATLAS),
                  theme = theme(plot.caption = element_text(size = SZ$caption, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag, face = "bold"))

# Canvas matched to two stacked 1204 x 875 images so neither is letterboxed.
save_fig(supp_atlas, SUPP_ATLAS, width = 11, height = 16)
save_figure_folder(supp_atlas,
  setNames(lapply(panels, panel, width = 11, height = 8),
           paste0(c("A_", "B_"), names(panels), "_atlas")),
  SUPP_ATLAS, width = 11, height = 16)

message("\nWritten to ", FIG_DIR)
