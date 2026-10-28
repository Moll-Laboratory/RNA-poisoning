# =============================================================================
# Script 07b: gseaplot2 panels for the GO terms picked from 07_gsea.R.
# =============================================================================
# One figure per cell type x GO term, two columns: uncorrected (left) and
# DecontX-corrected (right), so the term's fate is visible in one glance.
#
# The middle rail of each column is the usual gseaplot2 tick plot - one tick per
# gene of the term, at its position in the ranking - recoloured: black for an
# ordinary gene, red for a gene in the ambient set. Red ticks bunched at the left
# of the rail mean the term's enrichment score is being carried up by soup.
#
# Reads data/gsea_D14.rds (written by 07_gsea.R). Set TERMS below to the GO IDs
# you want; leaving it NULL auto-picks the most ambient-driven significant terms.
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(cowplot)
})

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data")
GSEA_DIR <- file.path(BASE_DIR, "figures", "gsea")
dir.create(GSEA_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(BASE_DIR, "code", "figure_style.R"))   # save_fig

# Terms to draw, as cell type -> GO IDs. NULL = auto-pick (see below).
# Picked from the 07_gsea.R bar plots: myeloid / macrophage programs called in a
# lymphocyte, with an ambient-heavy leading edge, all lost after DecontX. The
# ribosomal "translation at (pre/post)synapse" terms top the ambient ranking but
# are soup housekeeping rather than a lineage program, so they are not drawn.
TERMS <- list(
  `B cells`  = c("GO:0097529",   # myeloid leukocyte migration   23/42 LE ambient
                 "GO:0002548",   # monocyte chemotaxis            9/12
                 "GO:0030595",   # leukocyte chemotaxis          21/40
                 "GO:0006954"),  # inflammatory response         66/148
  `T cells`  = c("GO:0042116",   # macrophage activation         11/27
                 "GO:0030099",   # myeloid cell differentiation  49/111
                 "GO:0071621",   # granulocyte chemotaxis        12/18
                 "GO:0006954"),  # inflammatory response         57/135
  `NK cells` = c("GO:0006956",   # complement activation          4/9
                 "GO:0006959")   # humoral immune response        8/22
)

N_AUTO       <- 4          # terms per cell type when auto-picking
AMBIENT_COL  <- "#C0392B"  # red   = gene in the ambient set
PLAIN_COL    <- "black"    # black = everything else
REL_HEIGHTS  <- c(1.5, 0.5, 1)

g <- readRDS(file.path(DATA_DIR, "gsea_D14.rds"))
ambient_set <- g$ambient_set
term_tbl    <- g$terms


# --- 1. Which terms ---------------------------------------------------------
# Auto-pick: significant before correction, then the highest ambient share of the
# leading edge. That is the pick the bar plots in 07_gsea.R visualise.

if (is.null(TERMS)) {
  TERMS <- lapply(g$cell_types, function(ct) {
    d <- term_tbl[term_tbl$cell_type == ct & term_tbl$padj < 0.05, ]
    head(d$ID[order(-d$amb_frac_core)], N_AUTO)
  })
  names(TERMS) <- g$cell_types
}


# --- 2. One gseaplot2 column, ticks recoloured ------------------------------
# gseaplot2 returns a plain list of three ggplots. Panel 2 holds the tick rail;
# its data frame carries the gene symbol and rank of every gene, so the ambient
# ticks can be drawn again on top in red rather than rebuilding the panel.

gsea_column <- function(res, id, title, subtitle) {
  p <- gseaplot2(res, geneSetID = id, color = PLAIN_COL,
                 rel_heights = REL_HEIGHTS, subplots = 1:3)

  # gseaplot2 paints a blue-to-red rank band across the bottom of the rail; it
  # duplicates the ranked-metric panel below and its red competes with the
  # ambient ticks, so it is dropped before the red ticks go on.
  p[[2]]$layers <- Filter(function(l) !inherits(l$geom, "GeomRect"), p[[2]]$layers)

  ticks <- p[[2]]$data
  ticks <- ticks[ticks$position == 1 & ticks$gene %in% ambient_set, ]
  if (nrow(ticks) > 0)
    p[[2]] <- p[[2]] + geom_linerange(data = ticks,
                                      aes(x = x, ymin = ymin, ymax = ymax),
                                      colour = AMBIENT_COL, linewidth = 0.5,
                                      inherit.aes = FALSE)

  p[[1]] <- p[[1]] + ggtitle(title) +
    labs(subtitle = subtitle) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
          plot.subtitle = element_text(hjust = 0.5, size = 7.5, colour = "grey25"))

  # Margin on the assembled column, not the panels: gseaplot2 gives the panels
  # negative top margins so they butt together, and overriding those adds gaps.
  plot_grid(plotlist = p, ncol = 1, align = "v", axis = "lr",
            rel_heights = REL_HEIGHTS) +
    theme(plot.margin = margin(r = 0.5, l = 0.15, unit = "cm"))
}


# --- 3. One figure per cell type x term -------------------------------------

stat_line <- function(row, after = FALSE) {
  if (after)
    sprintf("NES %.2f, padj %.2g", row$NES_after, row$padj_after)
  else
    sprintf("NES %.2f, padj %.2g | %d of %d leading-edge genes ambient (%.0f%%)",
            row$NES, row$padj, row$core_ambient, row$core_size, 100 * row$amb_frac_core)
}

message("Drawing gseaplot2 panels:")
for (ct in names(TERMS)) {
  for (id in TERMS[[ct]]) {
    row <- term_tbl[term_tbl$cell_type == ct & term_tbl$ID == id, ]
    if (nrow(row) == 0) { message("  skip ", ct, " ", id, " (not in table)"); next }

    before <- gsea_column(g$gsea$none[[ct]],    id, "Uncorrected",       stat_line(row))
    # The corrected arm may not contain the term at all if it fell below minGSSize.
    after  <- if (id %in% g$gsea$decontx[[ct]]@result$ID)
      gsea_column(g$gsea$decontx[[ct]], id, "DecontX corrected", stat_line(row, TRUE))
    else ggdraw() + draw_label("term not tested after correction", size = 9, colour = "grey40")

    header <- ggdraw() + draw_label(sprintf("%s - %s (%s)", ct, row$Description, id),
                                    fontface = "bold", size = 11)
    footer <- ggdraw() + draw_label(
      "Tick rail: one tick per gene of the term at its rank. Red = gene in the ambient set (top 80% of DecontX-removed counts).",
      size = 7.5, colour = "grey30")

    fig <- plot_grid(header, plot_grid(before, after, ncol = 2), footer,
                     ncol = 1, rel_heights = c(0.07, 1, 0.05))

    name <- sprintf("GSEA_%s_%s", gsub(" ", "_", ct), gsub(":", "", id))
    save_fig(fig, name, 11, 5.5, dir = GSEA_DIR)
  }
}

message("\nDone: ", GSEA_DIR)
