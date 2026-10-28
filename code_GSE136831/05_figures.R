# =============================================================================
# Script 05 (GSE136831): Main-figure layout for one correction arm, from the caches.
# =============================================================================
#   ARM = "decontx"  ->  Fig2       (main figure)
#   ARM = "soupx"    ->  SuppFig7   (same layout, orthogonal validation)
# Panels: A cell-type UMAP, B condition UMAP, C/D/E before-vs-after volcanoes
#         (IPF vs Control) for B, T and NK cells, F enrichment of the
#         contamination genes (04b).
# Also:   SuppFig_Enrichment_scores  padj vs Enrichr combined score (unnumbered)
#         volcanoes*/                one before/after pair per cell type
# The figures that need all three arms at once (SuppFig8, SuppFig9) are in
# 05b_supp_figures.R.
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

source(file.path("E:/solo-project-rna-contamination",
                 "code_GSE136831", "figure_style.R"))

LFC_CUT <- 0.58; PADJ_CUT <- 0.05
FIG_NAME <- FIG_NAMES[[ARM]]
SUFFIX   <- if (ARM == "decontx") "" else "_SoupX"   # for the volcano folders
ARM_LAB  <- if (ARM == "decontx") "DecontX" else "SoupX"

cells_after <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
degs_before <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
degs_after  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))
sets        <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))
pathways    <- readRDS(file.path(DATA_DIR, paste0("pathways_", ARM, ".rds")))

ct_levels <- ct_levels_for(readRDS(file.path(CACHE_DIR, "cells_none.rds")), cells_after)


# --- Panels A and B: UMAPs --------------------------------------------------

set.seed(1)
pA <- umap_plot(cells_after, "cell_type", CT_COLOURS, legend_rows = 3,
                levels = ct_levels_for(cells_after))
pB <- umap_plot(cells_after, "condition", CONDITION_COLOURS, labels = CONDITION_LABELS,
                levels = names(CONDITION_COLOURS))


# --- Panels C-E: volcanoes --------------------------------------------------

# The PanglaoDB "Macrophages" contamination genes (04b_pathways.R), ordered by
# contamination importance, plus CCL18 - used for the volcanoes_macrophage set.
PANGLAO_LABELS <- unique(c(pathways$macrophage_genes, FOCUS_GENE))

volcano <- function(degs, ct, contam_genes, state, label_genes = FOCUS_GENE) {
  d <- degs[degs$cell_type == ct, ]
  if (nrow(d) == 0) return(NULL)
  d$nlp   <- -log10(pmax(d$p_val_adj, 1e-300))
  d$class <- ifelse(d$p_val_adj < PADJ_CUT & abs(d$avg_log2FC) > LFC_CUT,
                    ifelse(d$avg_log2FC > 0, "Up", "Down"), "NS")
  d$is_contam <- d$gene %in% contam_genes
  lab <- d[d$gene %in% label_genes, ]   # absent after correction = not labelled

  rast(ggplot(d, aes(avg_log2FC, nlp)) +
    geom_point(aes(colour = class), size = SZ$volc_pt, alpha = 0.5) +
    geom_point(data = d[d$is_contam, ], colour = "#B7950B", size = SZ$volc_hit) +
    geom_hline(yintercept = -log10(PADJ_CUT), linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", linewidth = 0.3) +
    geom_text_repel(data = lab, aes(label = gene), size = SZ$gene_lab, max.overlaps = Inf,
                    min.segment.length = 0, segment.size = 0.3, box.padding = 0.6,
                    colour = "black", fontface = "bold.italic") +
    scale_colour_manual(values = c(Up = "#C0392B", Down = "#2471A3", NS = "grey80"), guide = "none") +
    labs(title = paste0(ct, " - ", state), x = "log2 fold change", y = "-log10 padj") +
    theme_classic(base_size = SZ$panel_base) +
    theme(plot.title = element_text(hjust = 0.5)))
}

volcano_pair <- function(ct, label_genes = FOCUS_GENE) {
  contam <- unique(sets$IPF$gene[sets$IPF$cell_type == ct])   # gold points
  p1 <- volcano(degs_before, ct, contam, "Uncorrected", label_genes)
  p2 <- volcano(degs_after,  ct, contam, "Corrected",   label_genes)
  if (is.null(p1) || is.null(p2)) return(NULL)
  p1 | p2
}

panel_or_note <- function(p, ct) {
  if (!is.null(p)) return(wrap_elements(p))
  wrap_elements(ggplot() + annotate("text", 0, 0, label = paste0(ct, ": too few cells to test")) + theme_void())
}


# --- Panel F: enrichment of the contamination genes --------------------------
# Top terms per pre-specified library from 04b_pathways.R, ranked by our padj.
# Each library sits in its own closed box, sized to its number of bars, with the
# term name written inside its bar. Blue = padj < 0.05; non-significant terms stay
# in, greyed, rather than being hidden.

enrichment_panel <- function(pw, n = c(`Cell type` = 6, Pathway = 10)) {
  box <- function(lib, heading, legend) {
    d <- pw$results[pw$results$library == lib, ]
    d <- head(d[order(d$p), ], n[[lib]])
    d$term  <- factor(sub(" WP[0-9]+$", "", d$term), levels = rev(sub(" WP[0-9]+$", "", d$term)))
    d$sig   <- factor(ifelse(d$padj < PADJ_CUT, "padj < 0.05", "not significant"),
                      levels = c("padj < 0.05", "not significant"))
    ggplot(d, aes(-log10(padj), term)) +
      geom_col(aes(fill = sig), width = 0.8, show.legend = TRUE) +
      geom_text(aes(x = 0, label = term), hjust = 0, nudge_x = 0.01 * max(-log10(d$padj)), size = SZ$term_lab) +
      scale_fill_manual(values = c(`padj < 0.05` = "#85C1E9", `not significant` = "grey85"),
                        drop = FALSE, name = NULL, guide = if (legend) "legend" else "none") +
      scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
      labs(title = heading, x = "-log10 adjusted p-value", y = NULL) +
      theme_bw(base_size = SZ$panel_base) +
      theme(plot.title = element_text(hjust = 0.5, size = SZ$box_title, face = "bold"),
            axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            panel.grid = element_blank(),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            legend.position = "bottom", legend.key.size = unit(SZ$enrich_key, "cm"))
  }
  wrap_elements(
    (box("Cell type", "Cell type (PanglaoDB 2021)", FALSE) /
       box("Pathway", "Pathway (WikiPathways 2024)", TRUE)) +
      plot_layout(heights = n) +
      plot_annotation(title = "Enrichment of contamination genes",
                      theme = theme(plot.title = element_text(hjust = 0.5, size = SZ$enrich_title))))
}

# The same top terms ranked two ways, kept as an unnumbered check: our padj
# (DE-tested background) vs Enrichr's combined score (its whole-library background).
enrichment_scores_plot <- function(pw, metric, n = c(`Cell type` = 6, Pathway = 10)) {
  r   <- pw$results[!is.na(pw$results[[metric]]), ]
  ord <- function(d) if (metric == "padj") d[order(d$p), ] else d[order(-d$combined_score), ]
  top <- do.call(rbind, lapply(split(r, r$library), function(d) head(ord(d), n[d$library[1]])))
  top$key   <- factor(paste0(top$library, "|", sub(" WP[0-9]+$", "", top$term)),
                      levels = rev(paste0(top$library, "|", sub(" WP[0-9]+$", "", top$term))))
  top$sig   <- factor(ifelse(top$padj < PADJ_CUT, "padj < 0.05", "n.s."), levels = c("padj < 0.05", "n.s."))
  top$value <- if (metric == "padj") -log10(top$padj) else top$combined_score
  ggplot(top, aes(value, key, fill = sig)) +
    geom_col(width = 0.7) +
    scale_y_discrete(labels = function(x) sub("^.*[|]", "", x)) +
    scale_fill_manual(values = c(`padj < 0.05` = "#85C1E9", n.s. = "grey85"), drop = FALSE, name = NULL) +
    facet_wrap(~library, ncol = 1, scales = "free_y") +
    labs(title = if (metric == "padj") "Ranked by adjusted p-value" else "Ranked by Enrichr combined score",
         x = if (metric == "padj") "-log10 padj" else "combined score", y = NULL) +
    theme_bw(base_size = SZ$panel_base) +
    theme(plot.title = element_text(hjust = 0.5), legend.position = "bottom", panel.grid = element_blank())
}


# --- Assemble Fig2 / SuppFig7 -------------------------------------------------

FIG_TITLE <- paste0("Ambient RNA contamination in ", SPECIES, " datasets",
                    if (ARM == "soupx") " (SoupX)" else "")
# Only the figure number goes under the figure; the method details belong in the
# manuscript legend (they made the bottom of the page unreadable).
FIG_NOTE  <- fig_label(FIG_NAME)

pC <- panel_or_note(volcano_pair("B cells"),  "B cells")
pD <- panel_or_note(volcano_pair("T cells"),  "T cells")
pE <- panel_or_note(volcano_pair("NK cells"), "NK cells")
pF <- enrichment_panel(pathways)

# A4 portrait cannot take two volcano pairs side by side: four volcanoes across
# 8.27 in leaves each one 2 in wide. In A4 mode every pair gets its own full-width
# row and the enrichment panel runs across the bottom.
main <- if (A4) {
  (pA | pB) / pC / pD / pE / pF +
  plot_layout(heights = c(2.35, 1.6, 1.6, 1.6, 3.7))
} else {
  (pA | pB) / (pC | pD) / (pE | pF) +
  plot_layout(heights = c(1.15, 1, 1))
}

main <- main +
  plot_annotation(tag_levels = "A", title = FIG_TITLE, caption = FIG_NOTE,
                  theme = theme(plot.title = element_text(size = SZ$title, face = "bold", hjust = 0.5),
                                plot.caption = element_text(size = SZ$caption, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag, face = "bold"))

message("Figure:")
save_fig(main, FIG_NAME, width = 15, height = 15.5)

# Figure folder (final-figures/Figure 2/ or SupFig 6/): the whole figure plus each
# panel alone at 600 dpi, every volcano as its own file. pC-pE are wrapped for the
# layout, so the pairs are rebuilt here to split them.
save_figure_folder(main, c(
  list(A_cell_type_UMAP = panel(pA, 7, 7.5), B_condition_UMAP = panel(pB, 7, 7.5)),
  pair_panels(volcano_pair("B cells"), "C", "B cells"),
  pair_panels(volcano_pair("T cells"), "D", "T cells"),
  pair_panels(volcano_pair("NK cells"), "E", "NK cells"),
  list(F_enrichment = panel(pF, 7, 7.5))), FIG_NAME, width = 15, height = 15.5)

# --- Default-canvas extras ----------------------------------------------------
# A4 mode writes the numbered figure and nothing else: the unnumbered
# enrichment-score check and the per-pair volcano folders are reference material
# and keep their own, deliberately wide, canvases.

if (!A4) {

  save_fig(enrichment_scores_plot(pathways, "padj") | enrichment_scores_plot(pathways, "combined_score"),
           paste0("SuppFig_Enrichment_scores", SUFFIX), width = 13, height = 7)

  # --- Volcano pairs: one file per cell type ----------------------------------
  # Two label sets per pair: CCL18 alone, and the PanglaoDB "Macrophages"
  # contamination genes plus CCL18.

  for (set in c("default", "macrophage")) {
    VOLC_DIR <- file.path(FIG_DIR, paste0("volcanoes", if (set == "macrophage") "_macrophage" else "", SUFFIX))
    dir.create(VOLC_DIR, recursive = TRUE, showWarnings = FALSE)
    n_written <- 0
    for (ct in ct_levels) {
      pp <- volcano_pair(ct, label_genes = if (set == "macrophage") PANGLAO_LABELS else FOCUS_GENE)
      if (is.null(pp)) next
      pp <- pp + plot_annotation(
        caption = paste0("IPF vs Control. Corrected = ", ARM_LAB,
                         ". Dashed lines: |log2FC| = 0.58, padj = 0.05; gold points: contamination genes."),
        theme = theme(plot.caption = element_text(size = 7, colour = "grey40")))
      for (ext in c("pdf", "png"))
        ggsave(file.path(VOLC_DIR, paste0("Volcano_", gsub("[^A-Za-z0-9]+", "_", ct),
                                          if (set == "macrophage") "_macrophage" else "", SUFFIX, ".", ext)),
               pp, width = 9, height = 4.5, dpi = 300, bg = "white")
      n_written <- n_written + 1
    }
    message("  saved ", n_written, " volcano pairs in ", basename(VOLC_DIR), "/")
  }
}

message("\nAll figures written to ", if (A4) A4_DIR else FIG_DIR)
