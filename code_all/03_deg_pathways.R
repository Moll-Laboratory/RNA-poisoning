# =============================================================================
# code_all/03: Do the B / T / NK pathway results change with correction? (Task 5)
# =============================================================================
# Claim to test: ambient RNA makes lymphocyte DEG lists look enriched for
# disease-associated (myeloid / inflammatory / fibrotic) pathways, and that
# enrichment fades once the soup is removed.
#
# For B, T and NK cells, every contrast, every dataset: over-representation of
# the significant DEGs (|log2FC| > 0.58, padj < 0.05; up and down separately),
# uncorrected vs DecontX. Libraries: GO Biological Process 2023 and WikiPathways
# 2024 (Enrichr, species-matched for WikiPathways). Background = every gene
# tested in that cell type and contrast in that arm. Same test as 04b_pathways.R.
#
# "Disease-associated" is a keyword list fixed BEFORE looking at results (below).
# The formal test: among terms significant before correction, are the
# disease-associated ones lost more often than the rest? (Fisher's exact test.)
# A term is "lost" when padj < 0.05 before and >= 0.05 after.
#
# 07_gsea.R is the rank-based (GSEA) version of this for mouse bleomycin D14;
# this script is the DEG-list (ORA) version, run on all three datasets.
#
# Writes data_all/deg_pathways.xlsx/.rds and figures_all/DEGPathways_*.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")
suppressPackageStartupMessages(library(writexl))

DISEASE_TERMS <- paste(c(
  "fibro", "collagen", "extracellular matrix", "TGF", "wound", "myeloid", "macrophage",
  "monocyte", "neutrophil", "granulocyte", "leukocyte migration", "chemotaxis",
  "chemokine", "inflammat", "complement", "phagocyt", "interleukin", "cytokine",
  "antigen processing", "MHC", "Toll", "lysosom"), collapse = "|")
is_disease <- function(term) grepl(DISEASE_TERMS, term, ignore.case = TRUE)

ARMS <- c(Uncorrected = "none", DecontX = "decontx")

all_terms <- list(); summary_rows <- list()

for (ds in names(DATASETS)) {
  cfg  <- DATASETS[[ds]]
  libs <- LIBRARIES(cfg$species)[c("GO BP", "Pathway")]
  gmts <- lapply(libs, read_gmt)
  amb  <- data_file(ds, "contamination_sets_decontx.rds")$ambient_set
  degs <- lapply(ARMS, function(a) degs_of(ds, a))
  message("\n=== ", cfg$label, " ===")

  for (ct in LYMPHOID) for (cn in cfg$contrasts) for (dir in c("up", "down")) {
    res <- lapply(names(ARMS), function(arm) {
      d <- degs[[arm]]
      d <- d[d$cell_type == ct & d$contrast == cn, ]
      if (!nrow(d)) return(NULL)
      sig <- d$p_val_adj < PADJ_CUT & (if (dir == "up") d$avg_log2FC > LFC_CUT else d$avg_log2FC < -LFC_CUT)
      out <- do.call(rbind, lapply(names(libs), function(l) {
        r <- ora(d$gene[sig], d$gene, gmts[[l]])
        if (is.null(r) || !nrow(r)) return(NULL)
        cbind(library = l, r)
      }))
      list(n_degs = sum(sig), terms = out)
    })
    names(res) <- names(ARMS)
    if (any(sapply(res, is.null))) next

    # Join before/after per term; a term absent after (< 3 hits) counts as padj 1.
    b <- res$Uncorrected$terms; a <- res$DecontX$terms
    if (is.null(b)) next
    key_b <- paste(b$library, b$term)
    key_a <- if (is.null(a)) character(0) else paste(a$library, a$term)
    t <- data.frame(dataset = ds, cell_type = ct, contrast = cn, direction = dir,
                    library = b$library, term = b$term,
                    overlap_before = b$overlap, padj_before = b$padj,
                    overlap_after = if (is.null(a)) 0 else a$overlap[match(key_b, key_a)],
                    padj_after    = if (is.null(a)) 1 else a$padj[match(key_b, key_a)],
                    genes_before  = b$genes, stringsAsFactors = FALSE)
    t$overlap_after[is.na(t$overlap_after)] <- 0
    t$padj_after[is.na(t$padj_after)] <- 1
    t$disease <- is_disease(t$term)
    # Share of the term's hits (before) that are in the ambient set.
    t$ambient_share_of_hits <- round(sapply(strsplit(t$genes_before, ";"),
                                            function(g) mean(g %in% toupper(amb))), 2)
    # Terms gained after correction (significant after only), for completeness.
    gained <- if (is.null(a)) 0 else sum(a$padj < PADJ_CUT & !(key_a %in% key_b[b$padj < PADJ_CUT]))
    all_terms[[paste(ds, ct, cn, dir)]] <- t

    s <- t[t$padj_before < PADJ_CUT, ]
    lost <- s$padj_after >= PADJ_CUT
    ft <- if (nrow(s) >= 2 && length(unique(s$disease)) == 2)
      fisher.test(table(factor(s$disease, c(TRUE, FALSE)), factor(lost, c(TRUE, FALSE)))) else NULL
    summary_rows[[paste(ds, ct, cn, dir)]] <- data.frame(
      dataset = ds, cell_type = ct, contrast = cn, direction = dir,
      degs_before = res$Uncorrected$n_degs, degs_after = res$DecontX$n_degs,
      sig_terms_before = nrow(s), kept = sum(!lost), lost = sum(lost), gained = gained,
      disease_terms_before = sum(s$disease), disease_terms_lost = sum(s$disease & lost),
      pct_disease_lost = round(100 * sum(s$disease & lost) / max(1, sum(s$disease)), 1),
      pct_other_lost   = round(100 * sum(!s$disease & lost) / max(1, sum(!s$disease)), 1),
      fisher_odds_ratio = if (is.null(ft)) NA else round(unname(ft$estimate), 2),
      fisher_p = if (is.null(ft)) NA else signif(ft$p.value, 3), stringsAsFactors = FALSE)
  }

  sm <- do.call(rbind, summary_rows[grepl(paste0("^", ds, " "), names(summary_rows))])
  print(sm[sm$direction == "up", c("cell_type", "contrast", "degs_before", "degs_after",
                                   "sig_terms_before", "lost", "gained", "disease_terms_before",
                                   "pct_disease_lost", "pct_other_lost", "fisher_p")], row.names = FALSE)

  # --- Figure for the main contrast, up-DEGs ------------------------------------------
  tt <- do.call(rbind, all_terms[grepl(paste0("^", ds, " .* ", cfg$main, " up$"), names(all_terms))])
  if (is.null(tt) || !nrow(tt)) next

  # Panel A: significant terms before vs after, split disease-associated / other.
  cnt <- do.call(rbind, lapply(split(tt, tt$cell_type), function(d) data.frame(
    cell_type = d$cell_type[1],
    state = rep(c("Uncorrected", "DecontX"), each = 2),
    class = rep(c("Disease-associated", "Other"), 2),
    n = c(sum(d$padj_before < PADJ_CUT & d$disease), sum(d$padj_before < PADJ_CUT & !d$disease),
          sum(d$padj_after  < PADJ_CUT & d$disease), sum(d$padj_after  < PADJ_CUT & !d$disease)))))
  cnt$state <- factor(cnt$state, levels = c("Uncorrected", "DecontX"))
  cnt$cell_type <- factor(cnt$cell_type, levels = LYMPHOID)
  pA <- ggplot(cnt, aes(state, n, fill = class)) +
    geom_col(width = 0.7) +
    facet_wrap(~cell_type, nrow = 1) +
    scale_fill_manual(values = c(`Disease-associated` = "#C0392B", Other = "grey70"), name = NULL) +
    labs(title = paste0("Significant terms from up-DEGs (", cfg$main, ", GO BP + WikiPathways)"),
         x = NULL, y = "terms with padj < 0.05") +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom",
          strip.background = element_blank(), strip.text = element_text(face = "bold"))

  # Panel B: the top disease-associated terms before correction, and where they go after.
  top <- do.call(rbind, lapply(split(tt, tt$cell_type), function(d) {
    d <- d[d$disease & d$padj_before < PADJ_CUT, ]
    head(d[order(d$padj_before), ], 6)
  }))
  if (!is.null(top) && nrow(top)) {
    top$label <- paste0(substr(short_term(top$term), 1, 55), "  [", top$cell_type, "]")
    top$label <- factor(top$label, levels = rev(unique(top$label)))
    long <- rbind(data.frame(label = top$label, state = "Uncorrected", v = -log10(top$padj_before)),
                  data.frame(label = top$label, state = "DecontX",     v = -log10(top$padj_after)))
    long$state <- factor(long$state, levels = c("Uncorrected", "DecontX"))
    pB <- ggplot(long, aes(v, label)) +
      geom_vline(xintercept = -log10(PADJ_CUT), linetype = "dashed", linewidth = 0.3) +
      geom_line(aes(group = label), colour = "grey60") +
      geom_point(aes(colour = state), size = 2) +
      scale_colour_manual(values = c(Uncorrected = "#C0392B", DecontX = "#2471A3"), name = NULL) +
      labs(title = "Top disease-associated terms before correction",
           x = "-log10 padj (dashed = 0.05)", y = NULL) +
      theme_bw(base_size = 8) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom",
            panel.grid.minor = element_blank())
  } else {
    pB <- ggplot() + annotate("text", 0, 0, label = "No disease-associated term significant before correction") +
      theme_void()
  }

  fig <- (pA | pB) + plot_layout(widths = c(1, 1.5)) +
    plot_annotation(tag_levels = "A",
                    title = paste0("Lymphocyte pathway enrichment before vs after DecontX - ", cfg$label),
                    caption = paste0("Disease-associated = term name matches: ", gsub("\\|", ", ", DISEASE_TERMS)),
                    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5),
                                  plot.caption = element_text(size = 6.5, colour = "grey40"))) &
    theme(plot.tag = element_text(face = "bold"))
  save_all(fig, paste0("DEGPathways_", ds), width = 14, height = 6.5)
  save_all(pA, paste0("DEGPathways_", ds, "_A_term_counts"), 6, 4.5)
  save_all(pB, paste0("DEGPathways_", ds, "_B_top_disease_terms"), 8, 6.5)
}

sm  <- do.call(rbind, summary_rows); rownames(sm) <- NULL
trm <- do.call(rbind, all_terms);    rownames(trm) <- NULL
saveRDS(list(summary = sm, terms = trm, disease_regex = DISEASE_TERMS),
        file.path(OUT_DIR, "deg_pathways.rds"))
write_xlsx(list(summary = sm,
                significant_before_or_after = trm[trm$padj_before < PADJ_CUT | trm$padj_after < PADJ_CUT, ]),
           file.path(OUT_DIR, "deg_pathways.xlsx"))
message("\nWritten: data_all/deg_pathways.xlsx, figures_all/DEGPathways_*")
