# =============================================================================
# Script 07: Unbiased GO (Biological Process) GSEA on B, T and NK cells at D14.
# =============================================================================
# Question: does ambient RNA poison GSEA as well as the per-gene DEG list?
#
# GSEA is rank-based over EVERY tested gene, so a contaminating transcript does
# not have to pass the DEG thresholds to matter - it only has to sit high in the
# ranking. That is why the genes marked here are the whole ambient set (the genes
# covering the top 80% of DecontX-removed counts), not the stricter contamination
# calls used by 04_contamination.R.
#
# Both arms are run on identical contrasts, so every term has a before (none) and
# an after (decontx) NES and padj. Nothing is pre-filtered and no term list is
# hard-coded: the GO universe is searched in full and terms are scored afterwards
# by how much of their leading edge is ambient.
#
# Writes to data/:
#   gsea_D14.rds    list(gsea = the gseaResult objects, terms = the merged table)
#   gsea_D14.xlsx   one sheet per cell type plus a combined sheet
# Writes to figures/gsea/:
#   GSEA_barplot_<cell type>   top terms, bar = NES, fill = ambient leading edge
#   GSEA_barplot_overview      the same three panels side by side
#
# Stage 2 (07b_gseaplots.R) draws the gseaplot2 panels for the terms picked here.
# No Seurat object is loaded - caches only, so this runs inside the RAM ceiling.
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(writexl)
  library(ggplot2)
})

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data")
CACHE_DIR <- file.path(DATA_DIR, "cache")
GSEA_DIR  <- file.path(BASE_DIR, "figures", "gsea")
dir.create(GSEA_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(BASE_DIR, "code", "figure_style.R"))   # save_fig, CT_COLOURS

TIMEPOINT  <- "D14"                                       # the fibrotic peak
CELL_TYPES <- c("B cells", "T cells", "NK cells")         # the recipient lineages
ARMS       <- c(none = "degs_none.rds", decontx = "degs_decontx.rds")
PADJ_CUT   <- 0.05
MIN_SIZE   <- 15     # GO terms smaller than this are noise at this sample size
MAX_SIZE   <- 500    # and larger ones are too generic to interpret
N_BARS     <- 15     # significant terms shown per cell-type bar plot
SEED       <- 2026   # fixed so the permutation p-values reproduce


# --- 1. The ambient set -----------------------------------------------------
# Same definition as 04_contamination.R criterion (c): the genes covering the top
# 80% of the counts DecontX removed, computed on barcodes shared by both arms.

sets        <- readRDS(file.path(DATA_DIR, "contamination_sets_decontx.rds"))
ambient_set <- sets$ambient_set
ambient     <- readRDS(file.path(DATA_DIR, "ambient_profile_decontx.rds"))
message(sprintf("Ambient set: %d genes", length(ambient_set)))


# --- 2. Ranked gene lists ---------------------------------------------------
# One ranking per cell type per arm: every gene FindMarkers tested at D14 vs
# Control, ordered by log2 fold change. logfc.threshold was 0 in 03_extract.R, so
# the list is the full transcriptome of that lineage, not a truncated DEG table.

degs <- lapply(ARMS, function(f) readRDS(file.path(CACHE_DIR, f)))

ranked_list <- function(d, ct) {
  d <- d[d$cell_type == ct & d$timepoint == TIMEPOINT, ]
  v <- d$avg_log2FC
  names(v) <- d$gene
  sort(v[!duplicated(names(v))], decreasing = TRUE)
}


# --- 3. GSEA ----------------------------------------------------------------
# pvalueCutoff = 1 keeps every term: a term that is significant before correction
# and non-significant after is exactly the result we are looking for, and it
# would be dropped from the corrected arm by any cutoff applied here.

run_gsea <- function(rk) {
  set.seed(SEED)
  gseGO(geneList = rk, OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "BP",
        minGSSize = MIN_SIZE, maxGSSize = MAX_SIZE,
        pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0,
        seed = TRUE, verbose = FALSE)
}

gsea <- list()
for (arm in names(ARMS)) {
  for (ct in CELL_TYPES) {
    rk <- ranked_list(degs[[arm]], ct)
    message(sprintf("GSEA %-8s %-9s %d genes ranked (%.2f to %.2f log2FC)",
                    arm, ct, length(rk), max(rk), min(rk)))
    res <- run_gsea(rk)
    gsea[[arm]][[ct]] <- res
    message(sprintf("   %d GO BP terms tested, %d with padj < %.2f",
                    nrow(res), sum(res@result$p.adjust < PADJ_CUT), PADJ_CUT))
  }
}


# --- 4. Score every term by how ambient its leading edge is -----------------
# The leading edge (core_enrichment) is the block of genes that actually drives a
# term's enrichment score. If ambient genes are over-represented there relative to
# the ranked background, the term is being carried by soup rather than by biology.

split_core <- function(x) if (is.na(x) || !nzchar(x)) character(0) else strsplit(x, "/")[[1]]

score_terms <- function(res, rk) {
  r  <- res@result
  bg <- names(rk)                                     # every gene in this ranking
  n_amb_bg <- sum(bg %in% ambient_set)                # ambient genes available

  core <- lapply(r$core_enrichment, split_core)
  # Term membership after clusterProfiler restricted each GO term to the ranking.
  term <- res@geneSets[r$ID]

  data.frame(
    ID              = r$ID,
    Description     = r$Description,
    setSize         = r$setSize,
    NES             = r$NES,
    pvalue          = r$pvalue,
    padj            = r$p.adjust,
    core_size       = lengths(core),
    core_ambient    = vapply(core, function(g) sum(g %in% ambient_set), integer(1)),
    term_ambient    = vapply(term, function(g) sum(g %in% ambient_set), integer(1)),
    # One-sided hypergeometric: are ambient genes enriched in the leading edge?
    amb_p           = mapply(function(g, n) phyper(sum(g %in% ambient_set) - 1, n_amb_bg,
                                                   length(bg) - n_amb_bg, n, lower.tail = FALSE),
                             core, lengths(core)),
    core_genes      = r$core_enrichment,
    stringsAsFactors = FALSE
  )
}

term_tbl <- do.call(rbind, lapply(CELL_TYPES, function(ct) {
  rk <- ranked_list(degs$none, ct)
  a  <- score_terms(gsea$none[[ct]], rk)
  b  <- score_terms(gsea$decontx[[ct]], ranked_list(degs$decontx, ct))

  # Fractions, then the corrected arm joined on GO ID so every row is before/after.
  a$amb_frac_core <- a$core_ambient / pmax(a$core_size, 1)
  a$amb_frac_term <- a$term_ambient / pmax(a$setSize, 1)
  a$amb_padj      <- p.adjust(a$amb_p, "BH")

  i <- match(a$ID, b$ID)
  a$NES_after   <- b$NES[i]
  a$padj_after  <- b$padj[i]
  a$core_after  <- b$core_size[i]
  a$cell_type   <- ct

  # Terms present only before correction were not scored after it at all.
  a$padj_after[is.na(a$padj_after)] <- 1
  a$status <- ifelse(a$padj >= PADJ_CUT, "n.s. before",
              ifelse(a$padj_after >= PADJ_CUT, "lost after correction", "kept"))
  a
}))

term_tbl <- term_tbl[order(term_tbl$cell_type, term_tbl$padj), ]
rownames(term_tbl) <- NULL

message("\nSignificant GO BP terms before correction, and their fate after:")
print(table(term_tbl$cell_type[term_tbl$padj < PADJ_CUT], term_tbl$status[term_tbl$padj < PADJ_CUT]))

# Where the poster-child genes sit in each ranking - reported, never assumed.
message("\nRank of Spp1 / Apoe / C1qa in each uncorrected ranking (of n genes):")
for (ct in CELL_TYPES) {
  rk <- ranked_list(degs$none, ct)
  for (g in c("Spp1", "Apoe", "C1qa"))
    message(sprintf("  %-9s %-5s rank %5s / %d  %s", ct, g,
                    if (g %in% names(rk)) which(names(rk) == g) else "NA", length(rk),
                    if (g %in% ambient_set) "(ambient)" else ""))
}


# --- 5. Bar plots: the pick list -------------------------------------------
# Top terms by padj, drawn as NES bars and filled by the ambient share of their
# leading edge. A dark bar is a term whose enrichment rests on soup genes.

wrap_term <- function(x, width = 42)
  sapply(strwrap(x, width = width, simplify = FALSE), paste, collapse = "\n")

barplot_ct <- function(ct) {
  d <- term_tbl[term_tbl$cell_type == ct & term_tbl$padj < PADJ_CUT, ]
  d <- head(d[order(d$padj), ], N_BARS)
  d <- d[order(d$amb_frac_core), ]        # most ambient-driven term at the top
  d$label <- factor(wrap_term(d$Description), levels = wrap_term(d$Description))

  ggplot(d, aes(NES, label, fill = amb_frac_core)) +
    geom_col(width = 0.72, colour = "grey30", linewidth = 0.2) +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
    # Ambient leading-edge count, and whether the term survives correction.
    geom_text(aes(label = sprintf("%d/%d%s", core_ambient, core_size,
                                  ifelse(status == "lost after correction", " *", ""))),
              hjust = ifelse(d$NES > 0, -0.15, 1.15), size = 2.6, colour = "grey20") +
    scale_fill_gradient(low = "grey92", high = "#C0392B", limits = c(0, 1),
                        name = "Ambient share of\nleading edge") +
    scale_x_continuous(expand = expansion(mult = c(0.12, 0.22))) +
    labs(title = ct, x = "Normalised enrichment score (NES)", y = NULL,
         subtitle = sprintf("D14 vs Control, uncorrected | %d of %d shown terms lost after DecontX (*)",
                            sum(d$status == "lost after correction"), nrow(d))) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 7, colour = "grey30"),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 7))
}

message("\nBar plots:")
plots <- lapply(CELL_TYPES, barplot_ct)
names(plots) <- CELL_TYPES
for (ct in CELL_TYPES)
  save_fig(plots[[ct]], paste0("GSEA_barplot_", gsub(" ", "_", ct)), 7.5, 5.5, dir = GSEA_DIR)

overview <- patchwork::wrap_plots(plots, ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
save_fig(overview, "GSEA_barplot_overview", 19, 5.8, dir = GSEA_DIR)


# --- 6. Save ----------------------------------------------------------------
# The gseaResult objects are kept so 07b can draw gseaplot2 without re-running.

saveRDS(list(gsea = gsea, terms = term_tbl, ambient_set = ambient_set,
             timepoint = TIMEPOINT, cell_types = CELL_TYPES),
        file.path(DATA_DIR, "gsea_D14.rds"))

xl_cols <- c("cell_type", "ID", "Description", "setSize", "NES", "padj",
             "NES_after", "padj_after", "status", "core_size", "core_ambient",
             "amb_frac_core", "amb_frac_term", "amb_padj", "core_genes")
sig <- term_tbl[term_tbl$padj < PADJ_CUT, xl_cols]
sheets <- c(list(all_significant = sig), split(sig, sig$cell_type))
names(sheets) <- substr(gsub("[]\\[/*?:]", "-", names(sheets)), 1, 31)
write_xlsx(sheets, file.path(DATA_DIR, "gsea_D14.xlsx"))

message("\nWrote data/gsea_D14.rds and data/gsea_D14.xlsx")
message("Next: pick terms from the bar plots, then run code/07b_gseaplots.R")
