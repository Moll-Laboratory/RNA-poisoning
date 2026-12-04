# =============================================================================
# code_figures: shared style and panel functions (sourced, never run alone).
# Figure 1 = mouse bleomycin (DS=BLM), Figure 2 = human IPF (DS=Human),
# Supplementary Figure 1 = mouse LPS (DS=LPS).
# =============================================================================
# A second, journal-style version of the figures (Nature Immunology format):
#   * every panel drawn at its PRINTED size (mm), 7 pt text, 5-6 pt axis labels,
#     0.25 pt lines, so nothing is rescaled when the figure is placed;
#   * one 180 mm (double-column) page per dataset;
#   * same colours as the manuscript: cell types = each dataset's CT_COLOURS,
#     red = uncorrected, grey = corrected, red/blue = up/down DEGs,
#     gold with black contour = ambient contamination, grey -> red gene gradient;
#   * minimal: no boxes on UMAPs, no titles where a key or the legend says it,
#     bar width 0.5.
# Caches and existing result files only (no Seurat object is loaded).
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(cowplot)
})

# Project root (data*/ folders) and the output folder; override with the
# BASE_DIR / V2_DIR environment variables instead of editing this file.
BASE   <- Sys.getenv("BASE_DIR", "F:/solo-project-rna-contamination")
V2     <- Sys.getenv("V2_DIR", file.path(BASE, "test-figures-v2"))
V2_DAT <- file.path(V2, "data")
DPI    <- 600
MM     <- 1 / 25.4                     # inches per mm

# --- Colours --------------------------------------------------------------------
UP_COL   <- "#C0392B"                  # DEG up   (volcano)
DOWN_COL <- "#2471A3"                  # DEG down (volcano)
NS_COL   <- "grey85"
GOLD     <- "#F1C40F"                  # ambient contamination, black contour
ARM_COL  <- c(Uncorrected = "#C0392B", DecontX = "grey70", SoupX = "grey40")
GENE_GRADIENT <- c("grey88", "#F5B7B1", "#CB4335", "#7B241C")
SIG_GRADIENT  <- c("#D6EAF8", "#5DADE2", "#1B4F72")   # enrichment -log10 padj

LFC_CUT  <- 0.58
PADJ_CUT <- 0.05

# --- Theme ------------------------------------------------------------------------
LW <- 0.25                             # line width (mm), ~0.7 pt
theme_v2 <- function(base = 7) {
  theme_classic(base_size = base) +
    theme(text = element_text(colour = "black"),
          axis.text = element_text(size = base - 1, colour = "black"),
          axis.title = element_text(size = base),
          axis.line = element_line(linewidth = LW, colour = "black"),
          axis.ticks = element_line(linewidth = LW, colour = "black"),
          axis.ticks.length = unit(0.8, "mm"),
          plot.title = element_text(size = base, hjust = 0.5, face = "plain",
                                    margin = margin(b = 1.5)),
          strip.background = element_blank(),
          strip.text = element_text(size = base, face = "plain", margin = margin(b = 1.5)),
          legend.title = element_text(size = base - 1),
          legend.text = element_text(size = base - 1),
          legend.key.size = unit(2.6, "mm"),
          legend.background = element_blank(),
          plot.margin = margin(2, 2, 2, 2, "mm"))
}

# --- Saving -----------------------------------------------------------------------
# Each panel is saved alone at its printed size; the assembled figure as PNG + PDF.
# Point layers are rasterised in the PDF only (ggrastr), keeping text vector.
save_panel <- function(p, dir, name, w_mm, h_mm) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w_mm * MM, height = h_mm * MM,
         dpi = DPI, bg = "white", limitsize = FALSE)
}

rast <- function(p) ggrastr::rasterise(p, layers = "Point", dpi = DPI)

# --- Dataset configuration ----------------------------------------------------------
# Everything that differs between the three figures lives here.
#   recipients  the two volcano lineages: one immune (B cells; the focus gene is a
#               contamination call there in all three datasets), one structural
#               (endothelial cells)
#   interest    genes named on the volcanoes when they are contamination calls:
#               macrophage markers (BLM, human) or neutrophil markers (LPS)
#   label_only  per cell type, replaces the label list (human endothelial: CCL18)
#   count_cts   cell types in the up / down GO-term count panel
#   gsea_force  c(cell type, GO ID) for the GSEA panel; without it gsea_pick()
#               searches the recipients for a lost inflammation-type term
MAC_MOUSE <- c("Spp1", "Apoe", "Lyz2", "C1qa", "C1qb", "C1qc", "Ctsb", "Ctsd", "Ctss", "Fn1",
               "Lgals3", "Fabp5", "Gpnmb", "Mmp12", "Cd68", "Psap", "Tyrobp", "Cd63", "Fcer1g",
               "Trem2", "Cd74", "H2-Aa", "H2-Ab1", "H2-Eb1")
NEU_MOUSE <- c("S100a8", "S100a9", "Lcn2", "Ngp", "Camp", "Ltf", "Il1b", "Retnlg", "Chil3",
               "Mmp8", "Mmp9", "Cxcr2", "Csf3r", "Ifitm1", "Wfdc21", "Slpi")
MAC_HUMAN <- c("CCL18", "SPP1", "APOE", "APOC1", "C1QA", "C1QB", "C1QC", "FN1", "CTSB", "CTSD",
               "CTSS", "LYZ", "FABP4", "MARCO", "GPNMB", "CD68", "MRC1", "TYROBP", "FCER1G",
               "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DRB5", "HLA-DRB6",
               "CST3", "PSAP", "LGALS3", "CHI3L1", "INHBA", "PLA2G7")
CONFIG <- list(
  BLM = list(
    fig = "Figure1_Mouse_BLM", dir = "data", style = "code/figure_style.R",
    contrast = "D14", sample = "sample_id",
    arms = c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx"),
    cond_short = c(Control = "Ctrl", Day7_BLM = "D7", Day14_BLM = "D14"),
    gene = "Spp1", extra_labels = character(0), cap = 1.5,
    # Fibroblasts, not endothelial cells: Spp1 is a strict contamination call there
    # (both methods) and disappears after correction; in endothelial cells a
    # residual Spp1 stays significant (padj 3e-4 / 1e-8), so it is never called.
    recipients = c("B cells", "Fibroblasts"), interest = MAC_MOUSE,
    cell_terms = c("Macrophages", "Alveolar Macrophages"),
    count_cts = c("B cells", "T cells", "NK cells", "Endothelial cells", "Fibroblasts"),
    gsea_force = c("T cells", "GO:0050729")),       # positive regulation of inflammatory response
  LPS = list(
    fig = "SuppFigure1_LPS", dir = "data_LPS", style = "code_LPS/figure_style.R",
    contrast = "D06", sample = "sample_id",
    arms = c(Uncorrected = "none", DecontX = "decontx"),       # no SoupX arm in LPS
    cond_short = c(Control = "Ctrl", Day3_LPS = "D3", Day6_LPS = "D6", Day15_LPS = "D15"),
    gene = "S100a8", extra_labels = "S100a9", cap = NA,
    recipients = c("B cells", "Endothelial cells"), interest = NEU_MOUSE,
    cell_terms = c("Neutrophils", "Macrophages"),
    count_cts = c("B cells", "T cells", "NK cells", "NKT", "Endothelial cells", "Fibroblasts")),
  Human = list(
    fig = "Figure2_Human_IPF", dir = "data_GSE136831", style = "code_GSE136831/figure_style.R",
    contrast = "IPF", sample = "subject",
    arms = c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx"),
    cond_short = c(Control = "Ctrl", IPF = "IPF"),
    gene = "CCL18", extra_labels = character(0), cap = NA,
    recipients = c("B cells", "Endothelial"), interest = MAC_HUMAN,
    cell_terms = c("Macrophages", "Alveolar Macrophages"),
    label_only = list(Endothelial = "CCL18"),
    count_cts = c("T cells", "DC", "pDC", "Endothelial", "Stromal", "Epithelial"),   # all-zero types (B, NK, ILC) left out
    # A pathway masked by the soup: regulation of angiogenesis in epithelial cells is
    # n.s. before correction (padj 0.12) and significantly DOWN after both methods
    # (0.0021 DecontX, 0.0081 SoupX). Here the CORRECTED arms carry the signal, so
    # they are drawn blue (as a downregulated term) and the uncorrected arm grey.
    gsea_force = c("Epithelial", "GO:0045765"),
    gsea_cols = c(Uncorrected = "grey55", DecontX = DOWN_COL, SoupX = DOWN_COL)))

load_dataset <- function(ds) {
  cfg <- CONFIG[[ds]]
  sty <- new.env()
  suppressMessages(sys.source(file.path(BASE, cfg$style), envir = sty))
  dd  <- file.path(BASE, cfg$dir)
  cfg$sty   <- sty
  cfg$cells <- lapply(cfg$arms, function(a) readRDS(file.path(dd, "cache", paste0("cells_", a, ".rds"))))
  cfg$degs  <- lapply(cfg$arms, function(a) {
    d <- readRDS(file.path(dd, "cache", paste0("degs_", a, ".rds")))
    if (!"contrast" %in% names(d)) d$contrast <- d$timepoint
    d[d$contrast == cfg$contrast, ]
  })
  corr <- cfg$arms[names(cfg$arms) != "Uncorrected"]
  cfg$calls <- lapply(corr, function(a) {
    s <- readRDS(file.path(dd, paste0("contamination_sets_", a, ".rds")))[[cfg$contrast]]
    s[, c("gene", "cell_type")]
  })
  cfg$pathways <- lapply(corr, function(a) readRDS(file.path(dd, paste0("pathways_", a, ".rds")))$results)
  # Soup composition (first correction arm): rank 1 = most-removed gene.
  cfg$ambient <- readRDS(file.path(dd, paste0("ambient_profile_", corr[[1]], ".rds")))
  cfg$gsea <- readRDS(file.path(V2_DAT, paste0("gsea_", ds, ".rds")))
  # One cell-type level set over every arm, so all legends and colours agree.
  cfg$ct_levels <- do.call(sty$ct_levels_for, unname(cfg$cells))
  cfg$ct_col <- if (exists("ct_palette", envir = sty)) sty$ct_palette(cfg$ct_levels) else
    sty$CT_COLOURS[cfg$ct_levels]
  cfg
}

# Genes called contamination for one recipient: by every correction method
# available (both DecontX and SoupX where SoupX exists), as in code/19.
agreed_calls <- function(cfg, ct)
  Reduce(intersect, lapply(cfg$calls, function(s) unique(s$gene[s$cell_type == ct])))

# Genes called contamination for one recipient by ANY correction method: the
# gold points on the volcanoes ("every RNA contaminant gets the gold dot").
union_calls <- function(cfg, ct)
  Reduce(union, lapply(cfg$calls, function(s) unique(s$gene[s$cell_type == ct])))


# =============================================================================
# Panels
# =============================================================================

# UMAP: small points at alpha 0.9, no box, no axes, no title.
umap_v2 <- function(cfg, arm) {
  d <- cfg$cells[[arm]]
  d$cell_type <- factor(d$cell_type, levels = cfg$ct_levels)
  set.seed(1)
  d <- d[sample(nrow(d)), ]
  rast(ggplot(d, aes(UMAP_1, UMAP_2, colour = cell_type)) +
    geom_point(size = 0.03, shape = 16, alpha = 0.9) +
    scale_colour_manual(values = cfg$ct_col, drop = FALSE, guide = "none") +
    theme_void() + theme(plot.margin = margin(2, 2, 2, 2, "mm")))
}

# Cell-type composition per condition: stacked bars (width 0.5) joined by flows,
# black contour on every block; mean of per-sample shares (code_all/datasets.R).
sankey_v2 <- function(cfg, arm) {
  suppressPackageStartupMessages(library(ggalluvial))
  d <- cfg$cells[[arm]]
  d$sample <- d[[cfg$sample]]
  n <- as.data.frame(table(sample = d$sample, cell_type = factor(d$cell_type, levels = cfg$ct_levels)),
                     stringsAsFactors = FALSE)
  n <- merge(n, unique(d[, c("sample", "condition")]), by = "sample")
  n$prop <- n$Freq / ave(n$Freq, n$sample, FUN = sum)
  m <- aggregate(prop ~ condition + cell_type, n, mean)
  m$prop <- ave(m$prop, m$condition, FUN = function(x) x / sum(x))
  m$condition <- factor(m$condition, levels = names(cfg$cond_short))
  m$cell_type <- factor(m$cell_type, levels = cfg$ct_levels)
  # % written inside a block when it is tall enough (>= 5% of cells); black on
  # light fills, white on dark. Blank labels keep the stacking identical to the bars.
  m$lab <- ifelse(m$prop >= 0.05, sprintf("%.0f", 100 * m$prop), "")
  lum <- apply(col2rgb(cfg$ct_col) / 255, 2, function(v) sum(v * c(0.299, 0.587, 0.114)))
  m$lab_col <- ifelse(lum[as.character(m$cell_type)] > 0.55, "black", "white")
  ggplot(m, aes(condition, prop, alluvium = cell_type, stratum = cell_type, fill = cell_type)) +
    geom_flow(alpha = 0.35, width = 0.5, curve_type = "sigmoid") +
    geom_stratum(width = 0.5, colour = "black", linewidth = 0.15) +
    geom_text(stat = "stratum", aes(label = lab, colour = lab_col), size = 4.5 / .pt) +
    scale_colour_identity() +
    scale_fill_manual(values = cfg$ct_col, guide = "none") +
    scale_x_discrete(labels = cfg$cond_short, expand = expansion(add = 0.35)) +
    scale_y_continuous(labels = function(x) paste0(100 * x), expand = c(0, 0),
                       breaks = seq(0, 1, 0.25)) +
    labs(x = NULL, y = "Cells (%)") +
    theme_v2()
}

# Volcano: grey n.s., red up, blue down; gold + black contour = contamination
# calls (same genes on the uncorrected and corrected plots); labels in italics.
# legend = TRUE draws the colour key under the plot (used on the first volcano).
volcano_v2 <- function(cfg, arm, ct, contam, labels, title, legend = FALSE) {
  d <- cfg$degs[[arm]]
  d <- d[d$cell_type == ct, ]
  d$nlp <- -log10(pmax(d$p_val_adj, 1e-300))
  d$class <- ifelse(d$p_val_adj < PADJ_CUT & abs(d$avg_log2FC) > LFC_CUT,
                    ifelse(d$avg_log2FC > 0, "Up", "Down"), "NS")
  d <- d[order(d$class != "NS"), ]
  hit <- d[d$gene %in% contam, ]
  lab <- d[d$gene %in% labels, ]
  hit$key <- "RNA contamination"
  d$class <- factor(d$class, levels = c("Up", "Down", "NS"))
  p <- ggplot(d, aes(avg_log2FC, nlp)) +
    geom_hline(yintercept = -log10(PADJ_CUT), linetype = "22", linewidth = 0.2, colour = "grey40") +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "22", linewidth = 0.2, colour = "grey40") +
    geom_point(aes(colour = class), size = 0.35, shape = 16, alpha = 0.7) +
    geom_point(data = hit, aes(fill = key), shape = 21, colour = "black", stroke = 0.2, size = 1.1) +
    geom_text_repel(data = lab, aes(label = gene), size = 5.5 / .pt, fontface = "italic",
                    max.overlaps = Inf, min.segment.length = 0, segment.size = 0.15,
                    box.padding = 0.5, point.padding = 0.15, force = 3, force_pull = 0.5,
                    nudge_x = 0.4, nudge_y = 0.06 * max(d$nlp), seed = 1) +
    scale_colour_manual(values = c(Up = UP_COL, Down = DOWN_COL, NS = NS_COL),
                        labels = c(Up = "Up", Down = "Down", NS = "n.s."), drop = FALSE, name = NULL,
                        guide = if (legend) guide_legend(order = 1, override.aes = list(size = 1.4, alpha = 1)) else "none") +
    scale_fill_manual(values = c(`RNA contamination` = GOLD), name = NULL,
                      guide = if (legend) guide_legend(order = 2, override.aes = list(size = 1.6)) else "none") +
    labs(title = title, x = expression(log[2]~"fold change"), y = expression(-log[10]~"adj."~italic(P))) +
    theme_v2()
  if (legend) p <- p + theme(legend.position = "bottom", legend.box = "vertical",
                             legend.spacing.y = unit(0, "mm"),
                             legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(0.5, "mm"),
                             legend.box.margin = margin(-2, 0, 0, 0, "mm"),
                             legend.key.width = unit(1.8, "mm"), legend.key.spacing.x = unit(0.4, "mm"),
                             legend.text = element_text(size = 5.5, margin = margin(l = 0.3, unit = "mm")))
  rast(p)
}

# Which genes are named on a recipient's volcanoes: the focus gene (and its
# partner) plus the genes of interest of that dataset (cfg$interest: macrophage
# markers, or neutrophil markers in LPS) that are contamination calls there, the
# most abundant in the soup first. cfg$label_only[[ct]] replaces the list for
# one cell type (e.g. human endothelial: CCL18 only).
volcano_labels <- function(cfg, ct, contam, n = 6) {
  if (!is.null(cfg$label_only[[ct]])) return(cfg$label_only[[ct]])
  d <- cfg$degs$Uncorrected
  d <- d[d$cell_type == ct & d$gene %in% intersect(contam, cfg$interest) & d$avg_log2FC > 0, ]
  top <- head(d$gene[order(cfg$ambient$rank[match(d$gene, cfg$ambient$gene)])], n)
  unique(c(cfg$gene, cfg$extra_labels, top))
}

# Dot plot of the focus gene across cell types, one facet per arm: size = %
# expressing, fill = mean expression (one capped scale for all arms).
dotplot_v2 <- function(cfg, min_cells = 20) {
  g <- cfg$gene
  dots <- do.call(rbind, lapply(names(cfg$arms), function(arm) {
    d <- cfg$cells[[arm]]
    s <- split(d[[g]], list(d$cell_type, d$condition), drop = TRUE, sep = "|")
    key <- do.call(rbind, strsplit(names(s), "|", fixed = TRUE))
    data.frame(arm = arm, cell_type = key[, 1], condition = key[, 2], n = lengths(s),
               pct = 100 * vapply(s, function(x) mean(x > 0), 0), avg = vapply(s, mean, 0))
  }))
  dots <- dots[dots$n >= min_cells, ]
  dots$arm <- factor(dots$arm, levels = names(cfg$arms))
  dots$condition <- factor(dots$condition, levels = names(cfg$cond_short))
  dots$cell_type <- factor(dots$cell_type, levels = rev(cfg$ct_levels))
  cap <- if (is.na(cfg$cap)) signif(quantile(dots$avg, 0.97), 2) else cfg$cap
  brks <- pretty(c(0, cap), 3); brks <- brks[brks < 0.8 * cap]
  ggplot(dots, aes(condition, cell_type)) +
    geom_point(aes(size = pct, fill = avg), shape = 21, colour = "black", stroke = 0.15) +
    facet_wrap(~arm, nrow = 1) +
    scale_fill_gradientn(colours = GENE_GRADIENT, limits = c(0, cap), oob = scales::squish,
                         breaks = c(brks, cap), labels = c(format(brks), paste0("\u2265", cap)),
                         name = "Mean\nexpression",
                         guide = guide_colourbar(frame.colour = "black", frame.linewidth = 0.2,
                                                 ticks.colour = "black", barwidth = unit(1.8, "mm"),
                                                 barheight = unit(10, "mm"), order = 1)) +
    scale_size_area(max_size = 3, limits = c(0, 100), breaks = c(10, 50, 90),
                    name = "% cells", guide = guide_legend(order = 2)) +
    scale_x_discrete(labels = cfg$cond_short) +
    labs(x = NULL, y = NULL, title = bquote(italic(.(g)))) +
    theme_v2() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = LW),
          panel.grid.major = element_line(colour = "grey93", linewidth = 0.15),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          panel.spacing = unit(1.2, "mm"),
          legend.key.height = unit(2.4, "mm"), legend.spacing.y = unit(1, "mm"))
}

# What the contamination genes are: PanglaoDB cell types and WikiPathways terms
# (over-representation, 04b_pathways.R), one column per correction method.
# Dot size = genes overlapping, fill = -log10 padj; n.s. terms grey.
# Cell types: the top n_cell by p, with cfg$cell_terms always shown (the
# disease-expanded source: macrophages, or neutrophils in LPS). Pathways: the disease-plausible terms
# (PATHWAY_KW: fibrosis, oxidative stress, TGF-beta, interleukins, chemokines,
# complement, microglia / Tyrobp phagocytosis ...) significant in the first
# correction arm, top n_path by p; generic terms (focal adhesion, pluripotency,
# actin) are left out.

PATHWAY_KW <- "fibros|oxidat|redox|TGF|interleukin|^IL [0-9]|chemokine|complement|inflamm|macrophage|microglia|interferon|IFN|toll|TNF|NF.?kB|phagocyt|senescence|prostaglandin|lung|tyrobp|cytokine(?!sis)"
# Infection / cancer maps that match a keyword only through shared genes.
PATHWAY_EXCLUDE <- "dengue|SARS|CoV|virus|viral|infection|cancer|tumou?r|leukemia|lymphoma|carcinoma"
# Always shown when tested (the fibrosis / inflammation / oxidative-stress terms).
PATHWAY_ALWAYS <- "^Lung Fibrosis|^Inflammatory Response Pathway|^Oxidative Stress And Redox|Proinflammatory And Profibrotic"
enrichment_v2 <- function(cfg, n_cell = 5, n_path = 5) {
  first <- cfg$pathways[[1]]
  ct <- first[first$library == "Cell type", ]; ct <- ct[order(ct$p), ]
  cell_terms <- unique(c(head(ct$term, n_cell), intersect(cfg$cell_terms, ct$term)))
  cell_terms <- ct$term[ct$term %in% cell_terms]                 # keep p order
  pw <- first[first$library == "Pathway" & first$padj < PADJ_CUT &
                grepl(PATHWAY_KW, sub(" WP[0-9]+$", "", first$term), ignore.case = TRUE, perl = TRUE), ]
  pw <- pw[!grepl(PATHWAY_EXCLUDE, pw$term, ignore.case = TRUE), ]
  # The disease terms of the hypothesis (PATHWAY_ALWAYS) are always shown - grey
  # when n.s. - plus the n_path most significant other relevant terms; all in p order.
  must <- first$term[first$library == "Pathway" & grepl(PATHWAY_ALWAYS, first$term, ignore.case = TRUE)]
  path_terms <- unique(c(must, head(setdiff(pw$term[order(pw$p)], must), n_path)))
  path_terms <- path_terms[order(first$p[match(path_terms, first$term)])]
  terms <- data.frame(library = rep(c("Cell type", "Pathway"), c(length(cell_terms), length(path_terms))),
                      term = c(cell_terms, path_terms))
  d <- do.call(rbind, lapply(names(cfg$pathways), function(a) {
    r <- cfg$pathways[[a]]
    x <- merge(terms, r[, c("library", "term", "padj", "overlap")], all.x = TRUE)
    x$arm <- a
    x
  }))
  short <- function(x) sub(" Pathway$", "", sub(" WP[0-9]+$", "", x))
  d$label <- short(d$term)
  d$label <- factor(d$label, levels = rev(unique(short(terms$term))))
  d$library <- factor(d$library, levels = c("Cell type", "Pathway"))
  d$arm <- factor(d$arm, levels = names(cfg$pathways))
  d$nlp <- ifelse(!is.na(d$padj) & d$padj < PADJ_CUT, -log10(d$padj), NA)
  ggplot(d[!is.na(d$overlap), ], aes(arm, label)) +
    geom_point(aes(size = overlap, fill = nlp), shape = 21, colour = "black", stroke = 0.15) +
    facet_grid(library ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = SIG_GRADIENT, na.value = "grey85",
                         name = expression(-log[10]~"adj."~italic(P)),
                         guide = guide_colourbar(frame.colour = "black", frame.linewidth = 0.2,
                                                 ticks.colour = "black", barwidth = unit(1.8, "mm"),
                                                 barheight = unit(9, "mm"), order = 1)) +
    scale_size_area(max_size = 3, name = "Genes", guide = guide_legend(order = 2)) +
    scale_y_discrete(labels = function(x) sapply(strwrap(x, 46, simplify = FALSE), paste, collapse = "\n")) +
    labs(x = NULL, y = NULL) +
    theme_v2() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = LW),
          panel.grid.major = element_line(colour = "grey93", linewidth = 0.15),
          strip.text.y = element_text(angle = 270, margin = margin(l = 1.5)),
          axis.text.y = element_text(size = 5.5, lineheight = 0.85),
          panel.spacing = unit(1, "mm"),
          legend.key.height = unit(2.4, "mm"))
}

# UP terms significant before correction and non-significant after EVERY
# correction in that dataset (a term absent after correction counts as lost).
lost_up_terms <- function(cfg, ct) {
  r0 <- cfg$gsea$none[[ct]]@result
  up <- r0[r0$p.adjust < PADJ_CUT & r0$NES > 0, ]
  if (!nrow(up)) return(up)
  lost <- Reduce(`&`, lapply(setdiff(names(cfg$gsea), "none"), function(a) {
    r <- cfg$gsea[[a]][[ct]]@result
    p <- r$p.adjust[match(up$ID, r$ID)]
    is.na(p) | p >= PADJ_CUT
  }))
  up <- up[lost, ]
  up[order(up$p.adjust), ]
}

# Terms that could pass for real biology in a disease contrast and so act as
# confounders: inflammation first, then immune / leukocyte / cytokine terms.
CONFOUNDER_TERMS <- c("GO:0006954",  # inflammatory response
                      "GO:0050729")  # positive regulation of inflammatory response
# Keyword tiers, searched in order (inflammation, then innate / leukocyte, then
# any immune term). "cytokine(?!sis)" keeps cytokinesis terms out.
CONFOUNDER_KW <- c("inflam",
                   "leukocyte|myeloid|neutrophil|macrophage|chemotaxis|cytokine(?!sis)|interleukin|interferon|tumor necrosis|innate|defense",
                   "immun")

# The GSEA panel's cell type and term, searched over the recipients and the
# count-panel cell types: a lost term from CONFOUNDER_TERMS, else the most significant lost term
# of the first CONFOUNDER_KW tier that has one. `cfg$gsea_force` = c(cell type, GO ID) overrides it.
gsea_pick <- function(cfg) {
  if (!is.null(cfg$gsea_force)) return(list(ct = cfg$gsea_force[[1]], term = cfg$gsea_force[[2]]))
  cts <- intersect(unique(c(cfg$recipients, cfg$count_cts)), names(cfg$gsea$none))
  lost <- do.call(rbind, lapply(cts, function(ct) {
    L <- lost_up_terms(cfg, ct)
    if (nrow(L)) data.frame(ct = ct, ID = L$ID, Description = L$Description, padj = L$p.adjust)
  }))
  if (is.null(lost)) stop("No lost UP term in ", paste(cts, collapse = " / "), " - set gsea_force")
  # Named terms first, then keyword tiers; within a tier the most significant
  # before correction, whichever cell type it is in.
  hit <- lost[lost$ID %in% CONFOUNDER_TERMS, ]
  for (kw in CONFOUNDER_KW) {
    if (nrow(hit)) break
    hit <- lost[grepl(kw, lost$Description, ignore.case = TRUE, perl = TRUE), ]
  }
  if (!nrow(hit)) stop("No lost inflammation-type term in ", paste(cts, collapse = " / "))
  hit <- hit[order(hit$padj), ][1, ]
  message(sprintf("  GSEA panel: %s, %s (%s), padj %.2g before correction", hit$ct, hit$ID,
                  hit$Description, hit$padj))
  list(ct = hit$ct, term = hit$ID)
}

# GSEA running-score plots, one gseaplot2 column per arm, shared RES axis, with
# NES and adj. P under each column title.
gsea_v2 <- function(cfg, term, ct) {
  suppressPackageStartupMessages(library(enrichplot))
  arm_keys <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
  arm_keys <- arm_keys[arm_keys %in% names(cfg$gsea)]
  runs <- lapply(arm_keys, function(k) cfg$gsea[[k]][[ct]])
  info <- lapply(runs, function(r) enrichplot:::gsInfo(r, term))
  lim  <- range(unlist(lapply(info, `[[`, "runningScore"))) + c(-0.04, 0.04)
  cols <- lapply(names(runs), function(a) {
    r <- runs[[a]]@result; r <- r[r$ID == term, ]
    p <- gseaplot2(runs[[a]], geneSetID = term, color = (if (is.null(cfg$gsea_cols)) ARM_COL else cfg$gsea_cols)[[a]], base_size = 6,
                   rel_heights = c(1.4, 0.35, 0.8), subplots = 1:3)
    for (i in seq_along(p[[1]]$layers)) { p[[1]]$layers[[i]]$aes_params$linewidth <- 0.45; p[[1]]$layers[[i]]$aes_params$size <- NULL }
    p[[1]] <- p[[1]] + scale_y_continuous(limits = lim) +
      labs(title = a, subtitle = sprintf("NES %.2f, adj. P %s", r$NES,
                                         trimws(formatC(r$p.adjust, format = "g", digits = 2))),
           y = if (a == names(runs)[1]) "Running enrichment\nscore" else NULL) +
      theme(legend.position = "none",
            plot.title = element_text(size = 7, hjust = 0.5, colour = "black"),
            plot.subtitle = element_text(size = 5, hjust = 0.5),
            axis.title.y = element_text(size = 6), axis.text = element_text(size = 5))
    p[[3]] <- p[[3]] + scale_x_continuous(breaks = function(l) pretty(l, 2), expand = c(0, 0)) + labs(x = "Rank", y = if (a == names(runs)[1]) "log2FC" else NULL) +
      theme(axis.title = element_text(size = 6), axis.text = element_text(size = 5))
    plot_grid(plotlist = p, ncol = 1, align = "v", axis = "lr", rel_heights = c(1.4, 0.35, 0.8))
  })
  desc <- runs[[1]]@result$Description[runs[[1]]@result$ID == term]
  head <- ggdraw() + draw_label(paste0(ct, ": ", desc), size = 6.5, fontface = "italic")
  plot_grid(head, plot_grid(plotlist = cols, nrow = 1), ncol = 1, rel_heights = c(0.08, 1))
}

# Number of significantly up- (or down-) regulated GO BP terms in the two
# recipient cell types per arm; bars width 0.5, black contour, count above each bar.
counts_v2 <- function(cfg, direction = c("up", "down"), show_legend = TRUE) {
  direction <- match.arg(direction)
  arm_keys <- c(Uncorrected = "none", DecontX = "decontx", SoupX = "soupx")
  arm_keys <- arm_keys[arm_keys %in% names(cfg$gsea)]
  cts <- intersect(cfg$count_cts, names(cfg$gsea$none))
  d <- do.call(rbind, lapply(cts, function(ct) do.call(rbind, lapply(names(arm_keys), function(a) {
    r <- cfg$gsea[[arm_keys[[a]]]][[ct]]@result
    n <- if (direction == "up") sum(r$p.adjust < PADJ_CUT & r$NES > 0) else
      sum(r$p.adjust < PADJ_CUT & r$NES < 0)
    data.frame(cell_type = ct, arm = a, n = n)
  }))))
  d$cell_type <- factor(d$cell_type, levels = cts)
  d$arm <- factor(d$arm, levels = names(arm_keys))
  ggplot(d, aes(arm, n, fill = arm)) +
    geom_col(width = 0.5, colour = "black", linewidth = 0.2) +
    geom_text(aes(label = n), vjust = -0.4, size = 4.5 / .pt) +
    facet_wrap(~cell_type, nrow = 1, scales = "free_y",
               labeller = as_labeller(function(x) sub("^Endothelial cells$", "Endothelial", x))) +
    scale_fill_manual(values = ARM_COL, name = NULL,
                      guide = if (show_legend) guide_legend(keywidth = unit(2.4, "mm"),
                                                           keyheight = unit(2.4, "mm")) else "none") +
    geom_blank(aes(y = 1)) +   # an all-zero panel still gets a 0-1 axis
    scale_y_continuous(expand = expansion(mult = c(0, 0.22)), limits = c(0, NA),
                       breaks = function(l) unique(floor(pretty(l, 4)))) +
    labs(x = NULL, y = paste0(if (direction == "up") "Up" else "Down", "regulated\nGO terms (n)")) +
    theme_v2() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(0, 0, -2, 0, "mm"), panel.spacing = unit(1.2, "mm"),
          strip.clip = "off", strip.text = element_text(size = 6),
          axis.text.y = element_text(size = 5))
}

# Key strip: cell types (filled circles, black contour). The volcano colour key
# sits under the first volcano instead. Drawn as its own small plot so it can be
# placed anywhere and saved as a panel of its own.
key_v2 <- function(cfg, ncol = if (max(nchar(cfg$ct_levels)) > 15) 5 else 6) {
  ct <- cfg$ct_levels
  k <- data.frame(label = ct, i = seq_along(ct) - 1)
  k$x <- k$i %% ncol; k$y <- -(k$i %/% ncol)
  ggplot(k) +
    geom_point(aes(x, y), shape = 21, size = 2, stroke = 0.25, colour = "black",
               fill = cfg$ct_col[ct]) +
    geom_text(aes(x + 0.09, y, label = label), hjust = 0, size = 6 / .pt) +
    scale_x_continuous(limits = c(-0.6, ncol)) +
    scale_y_continuous(expand = expansion(add = 0.5)) +
    coord_cartesian(clip = "off") + theme_void()
}
# Height (mm) the key strip needs: one 4.5 mm row per line of cell types.
key_height <- function(cfg, ncol = if (max(nchar(cfg$ct_levels)) > 15) 5 else 6)
  4.5 * ceiling(length(cfg$ct_levels) / ncol) + 2

# One-line volcano colour key (up / down / n.s. / RNA contamination), placed under
# the two uncorrected volcanoes so both keep the same size.
volcano_key <- function() {
  k <- data.frame(x = c(0, 0.9, 2, 3.1), label = c("Up", "Down", "n.s.", "RNA contamination"),
                  fill = c(UP_COL, DOWN_COL, NS_COL, GOLD), shape = c(16, 16, 16, 21))
  ggplot(k, aes(x, 0)) +
    geom_point(data = k[1:3, ], colour = k$fill[1:3], shape = 16, size = 1.4) +
    geom_point(data = k[4, ], fill = GOLD, colour = "black", shape = 21, size = 1.7, stroke = 0.25) +
    geom_text(aes(x = x + 0.15, label = label), hjust = 0, size = 6 / .pt) +
    scale_x_continuous(limits = c(-0.6, 6)) + coord_cartesian(clip = "off") + theme_void()
}

# =============================================================================
# DRAFT panel n (2026-10-28): the soup source, highlighted.
# =============================================================================
# Same over-representation results as enrichment_v2, but a fixed, hypothesis-led
# row set: cell-type signatures with the disease-associated source highlighted in
# its UMAP colour (macrophage family in BLM / IPF, neutrophils in LPS) and other
# myeloid signatures in grey for comparison; then the disease pathways (lung
# fibrosis, chemokine signalling, oxidative stress) with their contamination genes
# written under the name. Bars = -log10 adj. P, one per correction method (SoupX
# lighter); label = contamination genes in the term / term size. A term with < 3
# overlapping genes is not tested and has no bar ("< 3 genes").
N_DRAFT <- list(
  BLM   = list(cells = c("Macrophages", "Alveolar Macrophages", "Kupffer Cells", "Monocytes",
                         "Dendritic Cells", "Neutrophils"),
               source = c("Macrophages", "Alveolar Macrophages", "Kupffer Cells"), source_ct = "Macrophages",
               paths = c("Lung Fibrosis", "Chemokine Signaling Pathway", "Oxidative Stress And Redox Pathway",
                         "Tyrobp Causal Network In Microglia")),
  LPS   = list(cells = c("Neutrophils", "Monocytes", "Macrophages", "Alveolar Macrophages", "Dendritic Cells"),
               source = "Neutrophils", source_ct = "Neutrophils",
               paths = c("Lung Fibrosis", "Chemokine Signaling Pathway", "Oxidative Stress And Redox Pathway",
                         "Tyrobp Causal Network In Microglia")),
  Human = list(cells = c("Macrophages", "Alveolar Macrophages", "Kupffer Cells", "Monocytes",
                         "Dendritic Cells", "Neutrophils"),
               source = c("Macrophages", "Alveolar Macrophages", "Kupffer Cells"), source_ct = "Macrophages",
               paths = c("Lung Fibrosis", "Overview Of Proinflammatory And Profibrotic Mediators",
                         "TGF Beta Signaling Pathway", "Chemokine Signaling Pathway",
                         "Oxidative Stress And Redox Pathway")))

enrichment_draft <- function(cfg, ds, n_genes = 5) {
  sel <- N_DRAFT[[ds]]
  mouse <- cfg$sty$SPECIES == "mouse"
  gene_case <- function(g) if (mouse) paste0(substr(g, 1, 1), tolower(substring(g, 2))) else g
  rows <- rbind(data.frame(library = "Cell type", term = sel$cells),
                data.frame(library = "Pathway", term = sel$paths))
  d <- do.call(rbind, lapply(names(cfg$pathways), function(a) {
    r <- cfg$pathways[[a]]
    r$short <- sub(" WP[0-9]+$", "", r$term)
    i <- match(paste(rows$library, rows$term), paste(r$library, r$short))
    data.frame(rows, arm = a, padj = r$padj[i], overlap = r$overlap[i], size = r$set_size[i],
               genes = r$genes[i])
  }))
  d$nlp <- -log10(d$padj)
  # Role decides the colour: the source (UMAP colour), other cell types (grey),
  # pathways (dark slate). SoupX is the same colour, lighter.
  d$role <- ifelse(d$library == "Pathway", "Pathway",
                   ifelse(d$term %in% sel$source, "Source", "Other"))
  role_col <- c(Source = unname(cfg$ct_col[sel$source_ct]), Other = "grey70", Pathway = "#4D5656")
  d$fill <- role_col[d$role]
  d$alpha <- ifelse(d$arm == names(cfg$pathways)[1], 1, 0.45)
  # Pathway rows: their contamination genes (first correction arm) are written
  # after the count, to the right of the first bar.
  first <- d[d$arm == names(cfg$pathways)[1], ]
  gl <- vapply(seq_len(nrow(first)), function(i) {
    if (first$library[i] != "Pathway" || is.na(first$genes[i])) return("")
    g <- gene_case(strsplit(first$genes[i], ";")[[1]])
    g <- c(intersect(gene_case(c("SPP1", "CCL18", "S100A8", "S100A9", "IL1B")), g), g)
    paste(head(unique(g), n_genes), collapse = ", ")
  }, "")
  nice <- sub(" Pathway$", "", sub("^Overview Of ", "", first$term))
  key <- paste(first$library, first$term)
  d$label <- factor(nice[match(paste(d$library, d$term), key)], levels = rev(unique(nice)))
  d$genes_txt <- ifelse(d$arm == names(cfg$pathways)[1], gl[match(paste(d$library, d$term), key)], "")
  d$library <- factor(d$library, levels = c("Cell type", "Pathway"))
  d$arm <- factor(d$arm, levels = rev(names(cfg$pathways)))   # first arm on top in each pair
  d$txt <- ifelse(is.na(d$overlap), "< 3 genes", paste0(d$overlap, "/", d$size))
  # Genes after the count, first arm only; italic is set on the whole label.
  d$txt <- ifelse(nzchar(d$genes_txt), paste0(d$txt, "   ", d$genes_txt), d$txt)
  # Rows untested in every arm (< 3 genes everywhere) are dropped.
  keep <- tapply(!is.na(d$overlap), as.character(d$label), any)
  d <- d[keep[as.character(d$label)], ]
  d$label <- droplevels(d$label)
  xmax <- max(d$nlp, na.rm = TRUE)
  ggplot(d, aes(nlp, label, group = arm)) +
    geom_col(aes(fill = fill, alpha = alpha), position = position_dodge(width = 0.6), width = 0.5,
             colour = "black", linewidth = 0.15, na.rm = TRUE) +
    geom_text(aes(x = ifelse(is.na(nlp), 0, nlp), label = txt), position = position_dodge(width = 0.6),
              hjust = -0.15, size = 4.5 / .pt) +
    geom_vline(xintercept = -log10(PADJ_CUT), linetype = "22", linewidth = 0.2, colour = "grey40") +
    facet_grid(library ~ ., scales = "free_y", space = "free_y") +
    scale_fill_identity() + scale_alpha_identity() +
    scale_x_continuous(expand = expansion(mult = c(0, 0.25)), limits = c(0, xmax)) +
    coord_cartesian(clip = "off") +
    labs(x = expression(-log[10]~"adj."~italic(P)), y = NULL,
         caption = if (length(cfg$pathways) > 1) paste0("Solid: ", names(cfg$pathways)[1], "; light: ",
                                                       names(cfg$pathways)[2], ". Label: genes in term / term size.")
                   else "Label: contamination genes in term / term size.") +
    theme_v2() +
    theme(strip.text.y = element_text(angle = 270), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = 5.5, lineheight = 0.9),
          plot.caption = element_text(size = 5, colour = "grey30", hjust = 0),
          panel.spacing = unit(1.5, "mm"))
}

# --- Contamination module score (panel n; scores from 03_contamination_score.R) ---
# Score = AddModuleScore over the strict contamination calls; TOP = 50 keeps the 50
# calls most abundant in the soup (file contam_score_<DS>_top50.rds).
# UMAP: grey at or below the median of all cells -> red at the 99th percentile
# (palette only, no numbers); box plots: the disease condition of the volcano contrast.
SCORE_GRADIENT <- c("grey88", "#F5B7B1", "#CB4335", "#7B241C")
SCORE_DISEASE  <- c(BLM = "Day14_BLM", LPS = "Day6_LPS", Human = "IPF")

score_frame <- function(cfg, ds, top = 50) {
  s <- readRDS(file.path(V2_DAT, paste0("contam_score_", ds, if (top > 0) paste0("_top", top), ".rds")))
  d <- merge(cfg$cells$Uncorrected, s$score, by = "cell")
  d$cell_type <- factor(d$cell_type, levels = cfg$ct_levels)
  list(d = d, n_genes = length(s$genes))
}

score_umap <- function(d, cap, title = NULL, lo = quantile(d$score, 0.5)) {
  d <- d[order(d$score), ]                       # highest scores drawn last
  rast(ggplot(d, aes(UMAP_1, UMAP_2, colour = score)) +
    geom_point(size = 0.03, shape = 16, alpha = 0.9) +
    scale_colour_gradientn(colours = SCORE_GRADIENT, limits = c(lo, cap), oob = scales::squish,
                           name = NULL, breaks = (lo + cap) / 2, labels = NULL,  # no break on the frame ends
                           guide = guide_colourbar(frame.colour = "black", frame.linewidth = 0.2,
                                                   ticks = FALSE, display = "gradient",
                                                   title.position = "top", title.hjust = 0.5,
                                                   barwidth = unit(14, "mm"), barheight = unit(1.6, "mm"))) +
    labs(title = title) +
    theme_void(base_size = 7) +
    # legend under the UMAP (horizontal bar) so the UMAP gets the full panel width
    theme(plot.title = element_text(size = 7, hjust = 0.5),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-1, 0, 0, 0, "mm"),
          legend.title = element_text(size = 6), legend.text = element_text(size = 5),
          legend.ticks = element_blank(),
          plot.margin = margin(2, 2, 2, 2, "mm")))
}

score_by_type <- function(d, cfg, min_cells = 20) {
  n <- table(d$cell_type); d <- d[d$cell_type %in% names(n)[n >= min_cells], ]
  ord <- names(sort(tapply(d$score, droplevels(d$cell_type), median)))
  d$cell_type <- factor(d$cell_type, levels = ord)
  ggplot(d, aes(score, cell_type, fill = cell_type)) +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey50", linetype = "22") +
    geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.2, colour = "black") +
    scale_fill_manual(values = cfg$ct_col, guide = "none") +
    scale_x_continuous(breaks = scales::breaks_pretty(3)) +
    coord_cartesian(xlim = quantile(d$score, c(0.005, 0.995))) +
    labs(x = "Contamination score", y = NULL) +
    theme_v2() + theme(axis.text.y = element_text(size = 5.5))
}

# Panel n: score UMAP (all cells, or only the disease cells) | box plots (disease).
score_panel <- function(cfg, ds, top = 50, umap_disease_only = FALSE) {
  d <- score_frame(cfg, ds, top)$d
  lo <- quantile(d$score, 0.5); cap <- quantile(d$score, 0.99)
  dd <- d[d$condition == SCORE_DISEASE[[ds]], ]
  # wrap_elements: the UMAP's bottom legend must not shorten the box plots beside it
  (wrap_elements(full = score_umap(if (umap_disease_only) dd else d, cap, lo = lo)) | score_by_type(dd, cfg)) +
    plot_layout(widths = c(1, 1))
}
