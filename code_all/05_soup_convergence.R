# =============================================================================
# code_all/05: Do DecontX and SoupX agree on the soup - and is the soup a T cell
#              receives the same as the whole soup?
# =============================================================================
# How "the soup" is defined (03b_ambient_profile.R):
#   removed(gene) = uncorrected counts - corrected counts, summed over barcodes
#   present in both arms. Ranking genes by removed counts = ranking them by how
#   much of the ambient RNA they make up. Per lineage, the same subtraction is
#   done within one cell type only (ambient_by_celltype_<ARM>.rds): what the
#   correction took out of T cells, of B cells, ...
#
# Top 100 contaminants per method: genes ranked by removed counts AFTER removing
# soup housekeeping (mitochondrial, ribosomal incl. Rplp* / Rpsa, predicted Gm /
# AY genes, haemoglobin, Malat1). Without that filter 64 of the top 100 are
# housekeeping, the Venn overlap is trivial and every enrichment says
# "translation". 100 is fixed before looking.
#
# Panels:
#   A  Venn, whole soup: DecontX top 100 vs SoupX top 100
#   B  Venn, soup removed from T cells: DecontX vs SoupX
#   C  Venn, the two method-agreed sets: whole soup vs T-cell soup - how the soup
#      a T cell receives diverges from the soup as a whole
#   D  Cell-type inference (PanglaoDB 2021) of the agreed genes, whole vs T cells
#   E  Pathways (WikiPathways 2024) of the agreed genes, whole vs T cells
# Enrichment: one-sided hypergeometric, BH, background = every gene tested for DE
# (same test as 04b_pathways.R). Grey bars = padj >= 0.05.
#
# DATASET=BLM (default) or Human; both have a DecontX and a SoupX arm.
# Writes data_all/soup_convergence_<DATASET>.xlsx and figures_all/SoupConvergence_<DATASET>.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")
suppressPackageStartupMessages({
  library(ggvenn)
  library(writexl)
})

DS       <- Sys.getenv("DATASET", "BLM")
TOP_N    <- 100
N_BARS   <- 8
LINEAGE  <- "T cells"
cfg      <- DATASETS[[DS]]
METH_COL <- c(DecontX = "#2471A3", SoupX = "#D68910")

# Soup housekeeping, broader than datasets.R's rule (which misses Rplp* / Rpsa).
soup_housekeeping <- function(g) housekeeping(g) |
  grepl("^(RPLP[0-9]|RPSA$|MALAT1$)", toupper(g))

top_genes <- function(removed) {
  removed <- removed[!soup_housekeeping(names(removed)) & removed > 0]
  head(names(sort(removed, decreasing = TRUE)), TOP_N)
}

# --- Top-100 lists per method: whole soup and the T-cell soup ---------------------
lists <- list()
for (m in c("DecontX", "SoupX")) {
  arm  <- tolower(m)
  amb  <- data_file(DS, paste0("ambient_profile_", arm, ".rds"))
  byct <- data_file(DS, paste0("ambient_by_celltype_", arm, ".rds"))
  lists[[paste("Whole", m)]]  <- top_genes(setNames(amb$removed, amb$gene))
  lists[[paste("Tcell", m)]]  <- top_genes(byct$removed[, LINEAGE])
}
shared_whole <- intersect(lists$`Whole DecontX`, lists$`Whole SoupX`)
shared_t     <- intersect(lists$`Tcell DecontX`, lists$`Tcell SoupX`)
message(sprintf("%s | whole soup: %d of %d shared | T-cell soup: %d shared | whole vs T (agreed sets): %d shared",
                cfg$label, length(shared_whole), TOP_N, length(shared_t),
                length(intersect(shared_whole, shared_t))))
message("  T-cell-only agreed genes: ", paste(setdiff(shared_t, shared_whole), collapse = ", "))
message("  whole-only agreed genes:  ", paste(setdiff(shared_whole, shared_t), collapse = ", "))

# --- Enrichment of the two agreed sets ----------------------------------------------
universe <- unique(degs_of(DS, "none")$gene)
libs <- LIBRARIES(cfg$species)[c("Cell type", "Pathway")]
gmts <- lapply(libs, read_gmt)
sets <- list(`Whole soup` = shared_whole, `T-cell soup` = shared_t)
enr <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(names(libs), function(l) {
  r <- ora(sets[[s]], universe, gmts[[l]])
  if (is.null(r) || !nrow(r)) return(NULL)
  cbind(set = s, library = l, r)
}))))
for (s in names(sets)) for (l in names(libs)) {
  d <- head(enr[enr$set == s & enr$library == l, ], 3)
  message(sprintf("  %-11s %-9s %s", s, l, paste(sprintf("%s (%.1e)", short_term(d$term), d$padj), collapse = "; ")))
}

# --- Panels ---------------------------------------------------------------------------
venn <- function(a, b, labels, fills, title) {
  ggvenn(setNames(list(a, b), labels), fill_color = unname(fills), fill_alpha = 0.45,
         stroke_size = 0.6, stroke_color = "black", set_name_size = 4.2, text_size = 5,
         show_percentage = FALSE) +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11.5),
          plot.margin = margin(4, 14, 4, 14))
}
pA <- venn(lists$`Whole DecontX`, lists$`Whole SoupX`, names(METH_COL), METH_COL, "Whole soup")
pB <- venn(lists$`Tcell DecontX`, lists$`Tcell SoupX`, names(METH_COL), METH_COL, "Soup in T cells")
pC <- venn(shared_whole, shared_t, c("Whole soup", "T-cell soup"), c("grey70", "#4363d8"),
           "Method-agreed genes")

# Bars: -log10 padj, term written inside the bar; one facet per gene set.
enrich_bars <- function(lib, heading, legend = TRUE) {
  d <- enr[enr$library == lib, ]
  d <- do.call(rbind, lapply(split(d, d$set), function(x) head(x[order(x$p), ], N_BARS)))
  d$set  <- factor(d$set, levels = names(sets))
  d$term <- short_term(d$term)
  d$key  <- factor(paste(d$set, d$term, sep = "|"),
                   levels = rev(unique(paste(d$set, d$term, sep = "|")[order(d$set, d$p)])))
  d$sig  <- factor(ifelse(d$padj < PADJ_CUT, "padj < 0.05", "not significant"),
                   levels = c("padj < 0.05", "not significant"))
  ggplot(d, aes(-log10(padj), key, fill = sig)) +
    # show.legend = TRUE keeps the "not significant" key even when no bar is grey.
    geom_col(width = 0.78, colour = "black", linewidth = 0.25, show.legend = TRUE) +
    geom_text(aes(x = 0, label = paste0(term, "  (", overlap, ")")), hjust = 0,
              nudge_x = 0.02 * max(-log10(d$padj)), size = 3) +
    facet_wrap(~set, nrow = 1, scales = "free") +
    scale_y_discrete(labels = NULL) +
    scale_fill_manual(values = c(`padj < 0.05` = "#85C1E9", `not significant` = "grey85"),
                      name = NULL, drop = FALSE, guide = if (legend) "legend" else "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = heading, x = "-log10 adjusted p-value", y = NULL) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11.5),
          axis.ticks.y = element_blank(), axis.text = element_text(colour = "black"),
          strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.4),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
          legend.position = "bottom")
}
pD <- enrich_bars("Cell type", "Cell-type inference (PanglaoDB 2021)", legend = FALSE)
pE <- enrich_bars("Pathway", "Pathways (WikiPathways 2024)")

fig <- (pA | pB | pC) / pD / pE +
  plot_layout(heights = c(0.75, 1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13), legend.position = "bottom")
save_all(fig, paste0("SoupConvergence_", DS), width = 12, height = 13)
for (p in list(list(pA, "A_venn_whole"), list(pB, "B_venn_Tcells"), list(pC, "C_venn_whole_vs_T"),
               list(pD, "D_celltype"), list(pE, "E_pathways")))
  save_all(p[[1]], paste0("SoupConvergence_", DS, "_", p[[2]]),
           width = if (grepl("venn", p[[2]])) 4.5 else 11, height = if (grepl("venn", p[[2]])) 4 else 4.2)

# --- Gene lists and enrichment tables ---------------------------------------------------
pad <- function(x, n) c(x, rep(NA, n - length(x)))
n <- TOP_N
write_xlsx(list(
  top100 = data.frame(rank = 1:n, whole_DecontX = pad(lists$`Whole DecontX`, n), whole_SoupX = pad(lists$`Whole SoupX`, n),
                      Tcell_DecontX = pad(lists$`Tcell DecontX`, n), Tcell_SoupX = pad(lists$`Tcell SoupX`, n)),
  agreed = data.frame(gene = union(shared_whole, shared_t),
                      in_whole_soup = union(shared_whole, shared_t) %in% shared_whole,
                      in_Tcell_soup = union(shared_whole, shared_t) %in% shared_t),
  enrichment = enr[enr$padj < 0.25, ]),
  file.path(OUT_DIR, paste0("soup_convergence_", DS, ".xlsx")))
message("Written: data_all/soup_convergence_", DS, ".xlsx, figures_all/SoupConvergence_", DS)
