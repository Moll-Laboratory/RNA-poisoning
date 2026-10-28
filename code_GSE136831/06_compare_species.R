# =============================================================================
# Script 06 (GSE136831): Is it the same contamination in mouse and human?
# =============================================================================
# Compares, for the DecontX arm of both datasets:
#   1. the ambient profiles (what the soup is made of), and
#   2. the contamination gene sets (what the soup turns into false DEGs).
# Mouse uses its D14 set, where contamination is strongest.
#
# Orthologs are matched by upper-casing mouse symbols (Spp1 -> SPP1). That covers
# most 1:1 orthologs here but MISSES renamed genes (Lyz2 vs LYZ, H2-* vs HLA-*,
# Chil3 has no human ortholog); treat overlaps as a lower bound.
#
# Overlaps are tested against the universe of genes detected in both datasets,
# and repeated without housekeeping genes (mito, ribosomal), which dominate any
# soup and would otherwise inflate the agreement for trivial reasons.
#
# Also reports what genuine empty droplets contain, in the libraries that have them.
#
# Writes: data_GSE136831/species_comparison.csv, species_comparison_stats.csv,
#         empty_droplet_profiles.csv
#         figures_GSE136831/SuppFig_Ambient_Mouse_vs_Human.*, SuppFig_EmptyDroplets.*
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

BASE_DIR <- "E:/solo-project-rna-contamination"
M_DIR    <- file.path(BASE_DIR, "data")
H_DIR    <- file.path(BASE_DIR, "data_GSE136831")
FIG_DIR  <- file.path(BASE_DIR, "figures_GSE136831")

m_amb  <- readRDS(file.path(M_DIR, "ambient_profile_decontx.rds"))
h_amb  <- readRDS(file.path(H_DIR, "ambient_profile_decontx.rds"))
m_sets <- readRDS(file.path(M_DIR, "contamination_sets_decontx.rds"))
h_sets <- readRDS(file.path(H_DIR, "contamination_sets_decontx.rds"))

m_amb$human <- toupper(m_amb$gene)
m_amb <- m_amb[!duplicated(m_amb$human), ]

universe <- intersect(m_amb$human, h_amb$gene)
housekeeping <- function(g) grepl("^(MT-|RP[SL][0-9]|MRP[SL][0-9]|GM[0-9]|AY[0-9])", g)
message(sprintf("Genes detected in both species (ortholog by symbol): %d", length(universe)))


# --- Overlap statistics -----------------------------------------------------

overlap_test <- function(a, b, u, label) {
  a <- intersect(a, u); b <- intersect(b, u); k <- length(intersect(a, b))
  p <- phyper(k - 1, length(a), length(u) - length(a), length(b), lower.tail = FALSE)
  data.frame(comparison = label, universe = length(u), mouse = length(a), human = length(b),
             shared = k, expected = round(length(a) * length(b) / length(u), 1),
             fold_enrichment = round(k / (length(a) * length(b) / length(u)), 2),
             jaccard = round(k / length(union(a, b)), 3), p_hypergeom = signif(p, 3))
}

m_ambient_set <- toupper(m_sets$ambient_set)
m_contam      <- unique(toupper(m_sets$D14$gene))
h_contam      <- unique(h_sets$IPF$gene)
u_nohk        <- universe[!housekeeping(universe)]

stats <- rbind(
  overlap_test(m_ambient_set, h_sets$ambient_set, universe, "ambient set (80%)"),
  overlap_test(m_ambient_set, h_sets$ambient_set, u_nohk,   "ambient set, no housekeeping"),
  overlap_test(m_contam, h_contam, universe, "contamination genes"),
  overlap_test(m_contam, h_contam, u_nohk,   "contamination genes, no housekeeping"))

# How similar are the soups gene by gene? Spearman on ambient fractions.
shared <- merge(m_amb[m_amb$human %in% universe, c("human", "fraction", "rank")],
                h_amb[h_amb$gene %in% universe, c("gene", "fraction", "rank")],
                by.x = "human", by.y = "gene", suffixes = c("_mouse", "_human"))
rho_all  <- cor(shared$fraction_mouse, shared$fraction_human, method = "spearman")
nohk     <- !housekeeping(shared$human)
rho_nohk <- cor(shared$fraction_mouse[nohk], shared$fraction_human[nohk], method = "spearman")
stats$spearman_ambient <- c(round(rho_all, 3), round(rho_nohk, 3), NA, NA)

print(stats, row.names = FALSE)
write.csv(stats, file.path(H_DIR, "species_comparison_stats.csv"), row.names = FALSE)


# --- Gene table ---------------------------------------------------------------

count_ct <- function(df, g, upper = FALSE) {
  x <- if (upper) toupper(df$gene) else df$gene
  vapply(g, function(z) sum(x == z), integer(1))
}
genes <- sort(union(m_contam, h_contam))
tab <- data.frame(
  gene                 = genes,
  contam_mouse_D14     = genes %in% m_contam,
  mouse_n_cell_types   = count_ct(m_sets$D14, genes, upper = TRUE),
  contam_human_IPF     = genes %in% h_contam,
  human_n_cell_types   = count_ct(h_sets$IPF, genes),
  mouse_ambient_rank   = m_amb$rank[match(genes, m_amb$human)],
  human_ambient_rank   = h_amb$rank[match(genes, h_amb$gene)],
  stringsAsFactors = FALSE)
tab$both <- tab$contam_mouse_D14 & tab$contam_human_IPF
tab <- tab[order(-tab$both, -(tab$mouse_n_cell_types + tab$human_n_cell_types)), ]
write.csv(tab, file.path(H_DIR, "species_comparison.csv"), row.names = FALSE)

message(sprintf("\nContamination genes in BOTH species (%d):", sum(tab$both)))
print(head(tab[tab$both, ], 40), row.names = FALSE)

focus <- c("SPP1", "GPNMB", "FABP5", "APOE", "C1QA", "C1QB", "C1QC", "S100A8", "S100A9",
           "MMP12", "FN1", "CTSB", "CTSS", "CD74", "LYZ")
message("\nFocus genes:")
print(data.frame(gene = focus,
                 mouse_contam = focus %in% m_contam, human_contam = focus %in% h_contam,
                 mouse_rank = m_amb$rank[match(focus, m_amb$human)],
                 human_rank = h_amb$rank[match(focus, h_amb$gene)]), row.names = FALSE)


# --- Figure: ambient fraction, mouse vs human -------------------------------

shared$group <- ifelse(housekeeping(shared$human), "housekeeping (mito / ribosomal)",
                ifelse(shared$human %in% intersect(m_contam, h_contam), "contamination in both species",
                       "other"))
shared$group <- factor(shared$group, levels = c("other", "housekeeping (mito / ribosomal)",
                                                "contamination in both species"))
lab <- shared[shared$group == "contamination in both species", ]

p <- ggplot(shared[order(shared$group), ],
            aes(log10(fraction_mouse + 1e-7), log10(fraction_human + 1e-7), colour = group)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(data = lab, aes(label = human), size = 2.6, colour = "black",
                  fontface = "italic", max.overlaps = 30, segment.size = 0.2) +
  scale_colour_manual(values = c("other" = "grey80",
                                 "housekeeping (mito / ribosomal)" = "#5DADE2",
                                 "contamination in both species" = "#C0392B"), name = NULL) +
  labs(title = "Ambient RNA profile: mouse bleomycin lung vs human IPF lung",
       subtitle = sprintf("Share of counts removed by DecontX per gene | Spearman rho = %.2f (all), %.2f (no housekeeping)",
                          rho_all, rho_nohk),
       caption = "Orthologs matched by symbol (lower bound: misses Lyz2/LYZ, H2-*/HLA-*). Mouse GSE280003 D00-D14 CD45+; human GSE136831 3 Control + 3 IPF.",
       x = "log10 ambient fraction, mouse", y = "log10 ambient fraction, human") +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", plot.caption = element_text(size = 6.5, colour = "grey40"))

for (ext in c("pdf", "png"))
  ggsave(file.path(FIG_DIR, paste0("SuppFig_Ambient_Mouse_vs_Human.", ext)), p,
         width = 8, height = 7.5, dpi = 300, bg = "white")
message("\nSaved SuppFig_Ambient_Mouse_vs_Human (PDF + PNG)")


# --- Direct evidence: what is in genuine empty droplets? -------------------
# Descriptive only - NOT used for correction (see 02_pipeline.R for why). Reads
# the raw zUMIs files of libraries that actually contain >= 1,000 true empties
# (< 100 UMI, not called as cells), and compares gene shares in the empties
# with the same library's cells. In this draw that is the four 218C/219C
# control libraries and IPF library 040I.

suppressPackageStartupMessages(library(Matrix))
libs  <- readRDS(file.path(H_DIR, "sample_metadata.rds"))$libraries
cmeta <- readRDS(file.path(H_DIR, "cell_metadata.rds"))
gid   <- read.delim(gzfile(file.path(H_DIR, "gene_ids.txt.gz")), stringsAsFactors = FALSE)
sym   <- setNames(gid$HGNC_EnsemblAlt_GeneID, gid$Ensembl_GeneID)
EMPTY_GENES <- c("SPP1", "APOE", "C1QB", "CD74", "FABP5", "GPNMB", "CCL18", "LYZ")

empty_tab <- do.call(rbind, lapply(seq_len(nrow(libs)), function(i) {
  tmp <- tempfile(fileext = ".rds")
  R.utils::gunzip(file.path(H_DIR, "raw", libs$file[i]), destname = tmp, remove = FALSE, overwrite = TRUE)
  m <- readRDS(tmp)$umicount$inex$all; unlink(tmp)
  rownames(m) <- make.unique(ifelse(rownames(m) %in% names(sym), sym[rownames(m)], rownames(m)))
  umi    <- Matrix::colSums(m)
  called <- sub("^.*_", "", cmeta$CellBarcode_Identity[cmeta$Library_Identity == libs$library[i]])
  empty  <- setdiff(names(umi)[umi < 100], called)
  if (length(empty) < 1000) return(NULL)
  cells  <- intersect(called, colnames(m))
  share  <- function(b) { s <- Matrix::rowSums(m[, b, drop = FALSE]); s / sum(s) }
  se <- share(empty); sc <- share(cells)
  g  <- intersect(EMPTY_GENES, rownames(m))
  data.frame(library = libs$library[i], disease = libs$disease[i], n_empties = length(empty),
             gene = g, per10k_empties = round(1e4 * se[g], 2), per10k_cells = round(1e4 * sc[g], 2),
             ratio_empty_to_cell = round(se[g] / sc[g], 2), row.names = NULL)
}))
write.csv(empty_tab, file.path(H_DIR, "empty_droplet_profiles.csv"), row.names = FALSE)
message("\nGene share in genuine empty droplets vs cells (per 10k UMI):")
print(empty_tab, row.names = FALSE)

pe <- ggplot(empty_tab, aes(gene, ratio_empty_to_cell, colour = disease)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 2.2) +
  scale_colour_manual(values = c(Control = "#7F8C8D", IPF = "#8E44AD"), name = NULL) +
  scale_y_log10() +
  labs(title = "Macrophage transcripts in genuine empty droplets",
       subtitle = "Share of UMIs in < 100-UMI non-cell droplets relative to the same library's cells; one dot per library",
       caption = "Only libraries with >= 1,000 true empties (4 Control, 1 IPF). Dashed line: equal share in empties and cells.",
       x = NULL, y = "empty-droplet share / cell share (log scale)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(face = "italic"), legend.position = "top",
        plot.caption = element_text(size = 7, colour = "grey40"))
for (ext in c("pdf", "png"))
  ggsave(file.path(FIG_DIR, paste0("SuppFig_EmptyDroplets.", ext)), pe,
         width = 7, height = 4.5, dpi = 300, bg = "white")
message("Saved SuppFig_EmptyDroplets (PDF + PNG)")
