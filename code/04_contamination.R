# =============================================================================
# Script 04: Ambient profile, contamination gene sets, the three Excel files.
# =============================================================================
# Works only on the small caches from 03_extract.R - no Seurat object is loaded.
#
# A gene is called contamination in a cell type at a timepoint when it is
#   (a) significantly UP vs Control before correction,
#   (b) not significant after correction, and
#   (c) in the ambient set (the genes covering the top 80% of removed counts).
# Nothing is hard-coded: Spp1 and Gpnmb have to earn their place in (c).
#
# Writes to data/:
#   ambient_profile_<ARM>.rds     per-gene removed counts, fraction, rank
#   contamination_sets_<ARM>.rds  the classified sets (05_figures.R labels from this)
#   contamination_D07.xlsx / _D14.xlsx / _shared.xlsx
# =============================================================================

ARM <- "decontx"   # correction arm to assess; "none" is always the baseline
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")   # override for batch runs

suppressPackageStartupMessages(library(writexl))

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data")
CACHE_DIR <- file.path(DATA_DIR, "cache")

LFC_CUT  <- 0.58   # log2(1.5)
PADJ_CUT <- 0.05
AMBIENT_CUM <- 0.80   # ambient set = genes covering this share of removed counts

# SoupX outputs get their own filenames so they never overwrite the primary set.
PREFIX <- if (ARM == "decontx") "" else paste0(ARM, "_")


# --- 1. Ambient set ---------------------------------------------------------
# Computed by 03b_ambient_profile.R, which has to restrict the before/after
# subtraction to cells present in both arms - see the note in that script.

ambient <- readRDS(file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))
ambient_set <- ambient$gene[ambient$cum_share <= AMBIENT_CUM]
message(sprintf("Ambient set: %d genes cover %.0f%% of removed counts",
                length(ambient_set), 100 * AMBIENT_CUM))
message(sprintf("  top 10 = %.1f%% | top 50 = %.1f%% | top 100 = %.1f%% of soup",
                100 * ambient$cum_share[10], 100 * ambient$cum_share[50],
                100 * ambient$cum_share[100]))
message("  top 25: ", paste(head(ambient$gene, 25), collapse = ", "))

# Where the genes of interest actually land - reported, never assumed.
for (g in c("Spp1", "Gpnmb", "Ccl6", "Fabp5", "Apoe", "Cd74", "Lyz2")) {
  r <- ambient$rank[ambient$gene == g]
  message(sprintf("  %-6s rank %-6s %s", g,
                  if (length(r)) r else "NA",
                  if (length(r) && g %in% ambient_set) "(in ambient set)" else "(NOT in set)"))
}


# --- 2. Classify contamination ---------------------------------------------

deg_none <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
deg_arm  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))

key <- function(d) paste(d$cell_type, d$timepoint, d$gene, sep = "|")
deg_none$key <- key(deg_none)
deg_arm$key  <- key(deg_arm)

# Join before/after on cell type + timepoint + gene.
m <- merge(deg_none[, c("key", "cell_type", "timepoint", "gene",
                        "avg_log2FC", "p_val_adj", "pct.1", "pct.2", "n_cells_tp")],
           deg_arm[, c("key", "avg_log2FC", "p_val_adj")],
           by = "key", suffixes = c("_before", "_after"), all.x = TRUE)

# A gene missing from the corrected table was not testable after correction,
# which counts as "no longer significant".
m$avg_log2FC_after[is.na(m$avg_log2FC_after)] <- 0
m$p_val_adj_after[is.na(m$p_val_adj_after)]   <- 1

sig_before <- m$p_val_adj_before < PADJ_CUT & m$avg_log2FC_before >  LFC_CUT
sig_after  <- m$p_val_adj_after  < PADJ_CUT & abs(m$avg_log2FC_after) > LFC_CUT

contam <- m[sig_before & !sig_after & m$gene %in% ambient_set, ]
contam <- data.frame(
  gene             = contam$gene,
  cell_type        = contam$cell_type,
  timepoint        = contam$timepoint,
  log2FC_before    = round(contam$avg_log2FC_before, 3),
  padj_before      = contam$p_val_adj_before,
  log2FC_after     = round(contam$avg_log2FC_after, 3),
  padj_after       = contam$p_val_adj_after,
  pct_in_celltype  = round(contam$pct.1, 3),
  n_cells          = contam$n_cells_tp,
  ambient_rank     = ambient$rank[match(contam$gene, ambient$gene)],
  ambient_fraction = signif(ambient$fraction[match(contam$gene, ambient$gene)], 3),
  stringsAsFactors = FALSE
)
contam <- contam[order(contam$timepoint, contam$cell_type, contam$ambient_rank), ]

message(sprintf("\nContamination calls: D07 = %d, D14 = %d (cell type x gene pairs)",
                sum(contam$timepoint == "D07"), sum(contam$timepoint == "D14")))


# --- 3. Gene-level summaries ------------------------------------------------
# Collapse cell types so each gene appears once, with how many lineages it hit.

summarise_genes <- function(df) {
  if (nrow(df) == 0) return(df[0, ])
  s <- do.call(rbind, lapply(split(df, df$gene), function(d) data.frame(
    gene             = d$gene[1],
    n_cell_types     = nrow(d),
    cell_types       = paste(sort(unique(d$cell_type)), collapse = "; "),
    max_log2FC_before = max(d$log2FC_before),
    min_padj_before  = min(d$padj_before),
    ambient_rank     = d$ambient_rank[1],
    ambient_fraction = d$ambient_fraction[1],
    stringsAsFactors = FALSE)))
  s[order(-s$n_cell_types, s$ambient_rank), ]
}

d07 <- contam[contam$timepoint == "D07", ]
d14 <- contam[contam$timepoint == "D14", ]

# Shared = the same gene in the same cell type at both timepoints. These are the
# reproducible calls, so the volcano labels D14 plus anything shared with D07.
shared_keys <- intersect(paste(d07$gene, d07$cell_type), paste(d14$gene, d14$cell_type))
shared <- d14[paste(d14$gene, d14$cell_type) %in% shared_keys, ]

sets <- list(D07 = d07, D14 = d14, shared = shared,
             ambient_set = ambient_set,
             label_genes_D14 = sort(unique(c(d14$gene, shared$gene))))
saveRDS(sets, file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))


# --- 4. Excel workbooks for pathway analysis -------------------------------
# Sheet 1 is the gene-level summary to paste into Enrichr; the rest are the
# per-cell-type details behind it.

write_book <- function(df, file) {
  sheets <- c(list(genes_ranked = summarise_genes(df)),
              split(df, df$cell_type))
  sheets <- sheets[sapply(sheets, nrow) > 0]
  names(sheets) <- substr(gsub("[]\\[/*?:]", "-", names(sheets)), 1, 31)
  write_xlsx(sheets, file.path(DATA_DIR, file))
  message(sprintf("  %-34s %d genes, %d sheets", file,
                  nrow(sheets$genes_ranked), length(sheets)))
}

message("\nWriting Excel workbooks:")
write_book(d07,    paste0("contamination_", PREFIX, "D07.xlsx"))
write_book(d14,    paste0("contamination_", PREFIX, "D14.xlsx"))
write_book(shared, paste0("contamination_", PREFIX, "shared.xlsx"))

message("\nNext: 05_figures.R with ARM = \"", ARM, "\"")
