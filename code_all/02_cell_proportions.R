# =============================================================================
# code_all/02: Cell-population proportions, and expansion vs induction (Task 3)
# =============================================================================
# Question: are the soup-source lineages (macrophages, monocytes, neutrophils)
# actually EXPANDED in disease, or do they just carry more of the inflammatory
# transcript per cell? Either one puts more of that transcript into the soup.
#
# Per dataset, three panels:
#   A  Composition per condition: stacked bars joined by alluvial flows. Each bar
#      is the MEAN of the per-sample proportions, so every replicate weighs
#      the same however many cells it yielded.
#   B  Per-sample proportion of the source lineages, with a quasibinomial GLM
#      (cells of type / all cells ~ condition) per lineage, BH-adjusted. n = 3
#      per group (LPS D15 n = 2), so read p-values as rough.
#   C  Decomposition. A lineage's contribution of a transcript to the pool is
#      (its share of cells) x (mean per-cell expression), so on a log2 scale
#            log2FC(contribution) = log2FC(share) + log2FC(per-cell expression).
#      The two bars show how much of the change is expansion vs induction.
#
# Cell types: DecontX arm for A and B (the annotation the figures use; human
# labels are the authors' and identical in every arm). Panel C uses the
# UNCORRECTED arm, because the soup is made of uncorrected transcripts.
# Per-cell expression = mean of expm1(SCT log-normalised value), i.e. on the
# corrected-UMI scale, averaged over every cell of the lineage (zeros included).
# Proportions are of all cells in the library: CD45+ sorted in mouse (plus the
# few sorting impurities), whole-lung dissociation in human.
#
# Writes data_all/cell_proportions.xlsx and figures_all/CellProportions_*.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")
suppressPackageStartupMessages({
  library(ggalluvial)
  library(writexl)
})

tables <- list()

for (ds in names(DATASETS)) {
  cfg <- DATASETS[[ds]]
  sty <- style_of(ds)
  message("\n=== ", cfg$label, " ===")

  cells  <- cache(ds, "cells_decontx.rds")
  cells$sample    <- cells[[cfg$sample]]
  cells$condition <- factor(as.character(cells$condition), levels = names(sty$CONDITION_COLOURS))
  ct_levels <- sty$ct_levels_for(cells)
  cond_lab  <- sty$CONDITION_LABELS

  # --- Per-sample counts and proportions (composition() in datasets.R) -------------
  comp      <- composition(cells, ct_levels)
  n         <- comp$per_sample
  mean_prop <- comp$mean_prop

  # --- Quasibinomial GLM per lineage: is its share different from Control? ---------
  glm_tab <- do.call(rbind, lapply(levels(n$cell_type), function(ct) {
    d <- n[n$cell_type == ct, ]
    if (sum(d$Freq) < 30) return(NULL)                  # too rare to test
    fit <- tryCatch(glm(cbind(Freq, total - Freq) ~ condition, family = quasibinomial, data = d),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    co <- summary(fit)$coefficients
    co <- co[grepl("^condition", rownames(co)), , drop = FALSE]
    ctrl <- mean(d$prop[d$condition == "Control"])
    data.frame(dataset = ds, cell_type = ct, condition = sub("^condition", "", rownames(co)),
               pct_control = round(100 * ctrl, 2),
               pct_condition = round(100 * sapply(sub("^condition", "", rownames(co)),
                                                  function(cn) mean(d$prop[d$condition == cn])), 2),
               log2_odds_ratio = round(co[, "Estimate"] / log(2), 3),
               p = co[, ncol(co)], stringsAsFactors = FALSE, row.names = NULL)
  }))
  glm_tab$padj <- p.adjust(glm_tab$p, "BH")
  glm_tab$fold_change <- round(glm_tab$pct_condition / glm_tab$pct_control, 2)

  src <- names(cfg$sources)
  print(glm_tab[glm_tab$cell_type %in% src, c("cell_type", "condition", "pct_control",
                                                "pct_condition", "fold_change", "padj")], row.names = FALSE)

  # --- Panel A: alluvial composition bars (alluvial_plot() in datasets.R) -------------
  pA <- alluvial_plot(mean_prop, sty$CT_COLOURS, cond_lab)

  # --- Panel B: per-sample share of the source lineages ------------------------------
  b <- n[n$cell_type %in% src, ]
  b$cell_type <- factor(b$cell_type, levels = src)
  stars <- glm_tab[glm_tab$cell_type %in% src, ]
  stars$label <- ifelse(stars$padj < 0.001, "***", ifelse(stars$padj < 0.01, "**",
                 ifelse(stars$padj < 0.05, "*", "ns")))
  stars$cell_type <- factor(stars$cell_type, levels = src)
  stars$condition <- factor(stars$condition, levels = levels(n$condition))
  stars$y <- sapply(seq_len(nrow(stars)), function(i)
    1.12 * max(b$prop[b$cell_type == stars$cell_type[i]]))

  pB <- ggplot(b, aes(condition, prop, colour = condition)) +
    stat_summary(fun = mean, geom = "col", fill = NA, width = 0.6, linewidth = 0.4) +
    geom_point(size = 1.6, position = position_jitter(width = 0.08, seed = 1)) +
    geom_text(data = stars, aes(y = y, label = label), colour = "black", size = 2.6) +
    facet_wrap(~cell_type, scales = "free_y", nrow = 1) +
    scale_colour_manual(values = sty$CONDITION_COLOURS, labels = cond_lab, guide = "none") +
    scale_x_discrete(labels = cond_lab) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%"), limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Source lineages: share per sample (vs Control, quasibinomial GLM, BH)",
         x = NULL, y = "Share of cells") +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 35, hjust = 1),
          strip.background = element_blank(), strip.text = element_text(face = "bold"))

  # --- Panel C: expansion vs per-cell induction (uncorrected arm) ----------------------
  raw <- cache(ds, "cells_none.rds")
  raw$sample    <- raw[[cfg$sample]]
  raw$condition <- factor(as.character(raw$condition), levels = levels(cells$condition))

  dec <- do.call(rbind, lapply(src, function(ct) {
    g <- cfg$sources[[ct]]
    if (!g %in% names(raw) || !ct %in% raw$cell_type) return(NULL)
    # Per sample: share of cells, and mean per-cell expression in this lineage.
    per <- do.call(rbind, lapply(split(raw, raw$sample), function(s) data.frame(
      sample = s$sample[1], condition = s$condition[1],
      share = mean(s$cell_type == ct),
      expr  = mean(expm1(s[[g]][s$cell_type == ct])))))
    ctrl <- per[per$condition == "Control", ]
    do.call(rbind, lapply(setdiff(levels(per$condition), "Control"), function(cn) {
      x <- per[per$condition == cn, ]
      share_fc <- log2(mean(x$share) / mean(ctrl$share))
      expr_fc  <- log2(mean(x$expr)  / mean(ctrl$expr))
      data.frame(dataset = ds, lineage = ct, gene = g, condition = cn,
                 component = c("Expansion (share of cells)", "Induction (per-cell expression)",
                               "Total contribution"),
                 log2FC = c(share_fc, expr_fc, share_fc + expr_fc), stringsAsFactors = FALSE)
    }))
  }))
  dec$condition <- factor(dec$condition, levels = levels(cells$condition))
  dec$panel     <- factor(paste0(dec$lineage, " - ", dec$gene),
                          levels = unique(paste0(dec$lineage, " - ", dec$gene)))
  dec$component <- factor(dec$component, levels = c("Expansion (share of cells)",
                                                    "Induction (per-cell expression)",
                                                    "Total contribution"))

  pC <- ggplot(dec, aes(condition, log2FC, fill = component)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_col(position = position_dodge(0.8), width = 0.75) +
    facet_wrap(~panel, nrow = 1) +
    scale_fill_manual(values = c(`Expansion (share of cells)` = "#5DADE2",
                                 `Induction (per-cell expression)` = "#E67E22",
                                 `Total contribution` = "grey35"), name = NULL) +
    scale_x_discrete(labels = cond_lab) +
    labs(title = "Why the soup changes: lineage expansion vs per-cell induction (vs Control, uncorrected)",
         x = NULL, y = "log2 fold change vs Control") +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom",
          axis.text.x = element_text(angle = 35, hjust = 1),
          strip.background = element_blank(), strip.text = element_text(face = "bold.italic"))

  fig <- (pA | pB) / pC +
    plot_layout(widths = c(1, 1.4), heights = c(1.1, 1)) +
    plot_annotation(tag_levels = "A", title = paste0("Cell populations - ", cfg$label),
                    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13))) &
    theme(plot.tag = element_text(face = "bold"))
  save_all(fig, paste0("CellProportions_", ds), width = 13, height = 9)

  # Each panel alone at 600 dpi, for re-layout (Task 6).
  save_all(pA, paste0("CellProportions_", ds, "_A_composition"), 5.5, 5)
  save_all(pB, paste0("CellProportions_", ds, "_B_source_share"), 7, 4)
  save_all(pC, paste0("CellProportions_", ds, "_C_expansion_vs_induction"), 9, 4.2)

  tables[[paste0(ds, "_per_sample")]] <- data.frame(
    dataset = ds, n[, c("sample", "condition", "cell_type")],
    cells = n$Freq, sample_total = n$total, proportion = round(n$prop, 4))
  tables[[paste0(ds, "_GLM")]]        <- glm_tab
  tables[[paste0(ds, "_decomposition")]] <- dec[, c("dataset", "lineage", "gene", "condition", "component", "log2FC")]
  print(dec[dec$component != "Total contribution", c("lineage", "condition", "component", "log2FC")],
        row.names = FALSE, digits = 2)
}

write_xlsx(tables, file.path(OUT_DIR, "cell_proportions.xlsx"))
message("\nWritten: data_all/cell_proportions.xlsx, figures_all/CellProportions_*")
