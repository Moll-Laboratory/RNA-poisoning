# =============================================================================
# Script 05 (LPS): The main LPS supplementary figure, from the caches.
# =============================================================================
#   A cell-type UMAP (DecontX arm)          D volcano pair, T cells
#   B condition UMAP                        E S100a8 UMAP after DecontX
#   C volcano pair, B cells                 F enrichment of the artefact genes
# Also: volcanoes/  one before/after pair per cell type.
# 05b_supp_figures.R holds optional QC figures (marker dot plots, violins); they
# are not part of the submitted set, which is this one figure.
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

source(file.path("E:/solo-project-rna-contamination",
                 "code_LPS", "figure_style.R"))

LFC_CUT <- 0.58; PADJ_CUT <- 0.05

cells_after <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
degs_before <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
degs_after  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))
sets        <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))
pathways    <- readRDS(file.path(DATA_DIR, paste0("pathways_", ARM, ".rds")))

ct_levels <- ct_levels_for(readRDS(file.path(CACHE_DIR, "cells_none.rds")), cells_after)
PALETTE   <- ct_palette(ct_levels)


# --- Panels A and B: UMAPs --------------------------------------------------

set.seed(1)
pA <- umap_plot(cells_after, "cell_type", PALETTE, legend_rows = 3, levels = ct_levels)
pB <- umap_plot(cells_after, "condition", CONDITION_COLOURS, labels = CONDITION_LABELS,
                levels = names(CONDITION_COLOURS))


# --- Panels C-D: volcanoes --------------------------------------------------
# Lymphoid lineages make no neutrophil granule protein of their own, so anything
# they gain is the clearest test of soup. Labels carry both the genes that do
# leak here (S100a8/S100a9) and Spp1, which does not - the point of comparison
# with Figure 1. Plotted at the later timepoint, D06.

TP_MAIN <- "D06"
SOUP_LABELS <- c("S100a8", "S100a9", "Spp1")   # two that leak here, one that does not
LYMPHOID   <- c("B cells", "T cells", "NK cells", "NKT")
PANGLAO_LABELS <- unique(c(head(pathways$macrophage_genes, 10), FOCUS_GENE))

labels_for <- function(ct) if (ct %in% LYMPHOID) SOUP_LABELS else c(FOCUS_GENE, COMPARE_GENE)

volcano <- function(degs, ct, tp, contam_genes, state, label_genes = FOCUS_GENE) {
  d <- degs[degs$cell_type == ct & degs$timepoint == tp, ]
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
    # Labelled genes get a light-green point so they are not lost among the gold
    # contamination points; the label and its leader line stay black for legibility.
    geom_point(data = lab, colour = HIGHLIGHT_COL, size = SZ$volc_lab) +
    geom_text_repel(data = lab, aes(label = gene), size = SZ$gene_lab, max.overlaps = Inf,
                    min.segment.length = 0, segment.size = 0.3, box.padding = 0.6,
                    colour = "black", segment.colour = "black",
                    fontface = "bold.italic") +
    scale_colour_manual(values = c(Up = "#C0392B", Down = "#2471A3", NS = "grey80"), guide = "none") +
    labs(title = paste0(ct, " - ", state), x = "log2 fold change", y = "-log10 padj") +
    theme_classic(base_size = SZ$panel_base) +
    theme(plot.title = element_text(hjust = 0.5)))
}

volcano_pair <- function(ct, tp, label_genes = FOCUS_GENE) {
  contam <- unique(sets$strict$gene[sets$strict$cell_type == ct & sets$strict$timepoint == tp])
  p1 <- volcano(degs_before, ct, tp, contam, "Uncorrected", label_genes)
  p2 <- volcano(degs_after,  ct, tp, contam, "Corrected",   label_genes)
  if (is.null(p1) || is.null(p2)) return(NULL)
  p1 | p2
}

panel_or_note <- function(p, ct) {
  if (!is.null(p)) return(wrap_elements(p))
  wrap_elements(ggplot() + annotate("text", 0, 0, label = paste0(ct, ": too few cells to test")) +
                  theme_void())
}


# --- Panel E: the focus gene after correction ---------------------------------
# S100a8 on the DecontX embedding: once the soup is removed it sits on the
# neutrophil island and nowhere else, which is the whole claim in one picture.
# The artefact-burden table it replaced lives in contamination_LPS_<ARM>.xlsx.

pE <- gene_umap(cells_after, FOCUS_GENE,
                title = paste0(FOCUS_GENE, " after DecontX correction")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = SZ$panel_title))


# --- Panel F: enrichment of the artefact genes -------------------------------
# Top terms per pre-specified library from 04b_pathways.R, ranked by our padj.
# Each library sits in its own closed box, term names written inside the bars.

enrichment_panel <- function(pw, n = c(`Cell type` = 6, Pathway = 10)) {
  box <- function(lib, heading, legend) {
    d <- pw$results[pw$results$library == lib, ]
    d <- head(d[order(d$p), ], n[[lib]])
    d$term <- factor(sub(" WP[0-9]+$", "", d$term), levels = rev(sub(" WP[0-9]+$", "", d$term)))
    d$sig  <- factor(ifelse(d$padj < PADJ_CUT, "padj < 0.05", "not significant"),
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


# --- Assemble the figure ------------------------------------------------------

pC <- panel_or_note(volcano_pair("B cells", TP_MAIN, SOUP_LABELS), "B cells")
pD <- panel_or_note(volcano_pair("T cells", TP_MAIN, SOUP_LABELS), "T cells")
pF <- enrichment_panel(pathways)

# A4 portrait cannot take two volcano pairs side by side: four volcanoes across
# 8.27 in leaves each one 2 in wide. In A4 mode every pair gets its own full-width
# row; panel E is a single UMAP, so it still fits beside the enrichment panel.
main <- if (A4) {
  (pA | pB) / pC / pD / (wrap_elements(pE) | pF) +
  plot_layout(heights = c(2.55, 1.8, 1.8, 3))
} else {
  (pA | pB) / (pC | pD) / (wrap_elements(pE) | pF) +
  plot_layout(heights = c(1.15, 1, 1))
}

main <- main +
  plot_annotation(tag_levels = "A",
                  title = "Ambient RNA contamination in non-fibrotic (LPS) mouse lung",
                  caption = fig_label(FIG_MAIN),
                  theme = theme(plot.title = element_text(size = SZ$title, face = "bold", hjust = 0.5),
                                plot.caption = element_text(size = SZ$caption, face = "bold", colour = "black"))) &
  theme(plot.tag = element_text(size = SZ$tag, face = "bold"))

message("Figure:")
save_fig(main, FIG_MAIN, width = 15, height = 15.5)

# Figure folder (final-figures/SupFig 4/): the whole figure plus each panel alone
# at 600 dpi, every volcano as its own file (pairs rebuilt here to split them).
save_figure_folder(main, c(
  list(A_cell_type_UMAP = panel(pA, 7, 7.5), B_condition_UMAP = panel(pB, 7, 7.5)),
  pair_panels(volcano_pair("B cells", TP_MAIN, SOUP_LABELS), "C", "B cells"),
  pair_panels(volcano_pair("T cells", TP_MAIN, SOUP_LABELS), "D", "T cells"),
  list(E_S100a8_UMAP_corrected = panel(pE, 6.5, 6),
       F_enrichment = panel(pF, 7, 7.5))), FIG_MAIN, width = 15, height = 15.5)



# --- Volcano pairs: one file per cell type and timepoint ----------------------
# A4 mode writes the numbered figure only; these keep their own wide canvas.

if (!A4) {

  VOLC_DIR <- file.path(FIG_DIR, "volcanoes")
  dir.create(VOLC_DIR, recursive = TRUE, showWarnings = FALSE)
  n_written <- 0
  for (ct in ct_levels) {
    for (tp in c("D03", "D06", "D15")) {
      pp <- volcano_pair(ct, tp, label_genes = labels_for(ct))
      if (is.null(pp)) next
      pp <- pp + plot_annotation(
        caption = paste0(tp, " LPS vs Control. Corrected = DecontX. Dashed lines: ",
                         "|log2FC| = 0.58, padj = 0.05; gold points: contamination genes."),
        theme = theme(plot.caption = element_text(size = 7, colour = "grey40")))
      for (ext in c("pdf", "png"))
        ggsave(file.path(VOLC_DIR, paste0("Volcano_", gsub("[^A-Za-z0-9]+", "_", ct), "_", tp, ".", ext)),
               pp, width = 9, height = 4.5, dpi = 300, bg = "white")
      n_written <- n_written + 1
    }
  }
  message("  saved ", n_written, " volcano pairs in volcanoes/")
}

message("\nAll figures written to ", if (A4) A4_DIR else FIG_DIR)
