# =============================================================================
# Script 04 (GSE136831): Contamination gene set and its Excel workbook.
# =============================================================================
# Same definition as mouse. A gene is contamination in a cell type when it is
#   (a) significantly UP in IPF vs Control before correction,
#   (b) not significant after correction, and
#   (c) in the ambient set (genes covering the top 80% of removed counts).
#
# Writes to data_GSE136831/:
#   contamination_sets_<ARM>.rds
#   contamination_IPF.xlsx   (SoupX: contamination_soupx_IPF.xlsx)
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages(library(writexl))

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_GSE136831")
CACHE_DIR <- file.path(DATA_DIR, "cache")

LFC_CUT <- 0.58; PADJ_CUT <- 0.05; AMBIENT_CUM <- 0.80
PREFIX  <- if (ARM == "decontx") "" else paste0(ARM, "_")

# --- Ambient set ------------------------------------------------------------
ambient <- readRDS(file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))
ambient_set <- ambient$gene[ambient$cum_share <= AMBIENT_CUM]
message(sprintf("Ambient set: %d genes cover %.0f%% of removed counts",
                length(ambient_set), 100 * AMBIENT_CUM))
message("  top 25: ", paste(head(ambient$gene, 25), collapse = ", "))
for (g in c("SPP1", "GPNMB", "FABP5", "APOE", "CD74", "LYZ", "C1QB", "CCL18")) {
  r <- ambient$rank[ambient$gene == g]
  message(sprintf("  %-6s rank %-6s %s", g, if (length(r)) r else "NA",
                  if (length(r) && g %in% ambient_set) "(in ambient set)" else "(NOT in set)"))
}

# --- Classify ---------------------------------------------------------------
deg_none <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
deg_arm  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))
deg_none$key <- paste(deg_none$cell_type, deg_none$gene)
deg_arm$key  <- paste(deg_arm$cell_type, deg_arm$gene)

m <- merge(deg_none[, c("key", "cell_type", "gene", "avg_log2FC", "p_val_adj", "pct.1", "n_cells_ipf")],
           deg_arm[, c("key", "avg_log2FC", "p_val_adj")],
           by = "key", suffixes = c("_before", "_after"), all.x = TRUE)
# Missing after correction = no longer testable = no longer significant.
m$avg_log2FC_after[is.na(m$avg_log2FC_after)] <- 0
m$p_val_adj_after[is.na(m$p_val_adj_after)]   <- 1

sig_before <- m$p_val_adj_before < PADJ_CUT & m$avg_log2FC_before > LFC_CUT
sig_after  <- m$p_val_adj_after  < PADJ_CUT & abs(m$avg_log2FC_after) > LFC_CUT
contam <- m[sig_before & !sig_after & m$gene %in% ambient_set, ]

contam <- data.frame(
  gene             = contam$gene,
  cell_type        = contam$cell_type,
  log2FC_before    = round(contam$avg_log2FC_before, 3),
  padj_before      = contam$p_val_adj_before,
  log2FC_after     = round(contam$avg_log2FC_after, 3),
  padj_after       = contam$p_val_adj_after,
  pct_in_celltype  = round(contam$pct.1, 3),
  n_cells_ipf      = contam$n_cells_ipf,
  ambient_rank     = ambient$rank[match(contam$gene, ambient$gene)],
  ambient_fraction = signif(ambient$fraction[match(contam$gene, ambient$gene)], 3),
  stringsAsFactors = FALSE)
contam <- contam[order(contam$cell_type, contam$ambient_rank), ]
message(sprintf("\nContamination calls: %d (cell type x gene), %d unique genes",
                nrow(contam), length(unique(contam$gene))))

# Artefact burden: share of each lineage's up-DEGs that are ambient artefacts.
burden <- do.call(rbind, lapply(split(m, m$cell_type), function(d) data.frame(
  cell_type = d$cell_type[1],
  up_degs   = sum(d$p_val_adj_before < PADJ_CUT & d$avg_log2FC_before > LFC_CUT),
  contamination = sum(contam$cell_type == d$cell_type[1]))))
burden$pct <- round(100 * burden$contamination / pmax(burden$up_degs, 1), 1)
print(burden[order(-burden$pct), ], row.names = FALSE)

saveRDS(list(IPF = contam, ambient_set = ambient_set, burden = burden),
        file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))

# --- Excel ------------------------------------------------------------------
summ <- if (nrow(contam)) do.call(rbind, lapply(split(contam, contam$gene), function(d) data.frame(
  gene = d$gene[1], n_cell_types = nrow(d),
  cell_types = paste(sort(d$cell_type), collapse = "; "),
  max_log2FC_before = max(d$log2FC_before), min_padj_before = min(d$padj_before),
  ambient_rank = d$ambient_rank[1], ambient_fraction = d$ambient_fraction[1]))) else contam[0, ]
if (nrow(summ)) summ <- summ[order(-summ$n_cell_types, summ$ambient_rank), ]

sheets <- c(list(genes_ranked = summ, artefact_burden = burden), split(contam, contam$cell_type))
sheets <- sheets[sapply(sheets, nrow) > 0]
names(sheets) <- substr(gsub("[]\\[/*?:]", "-", names(sheets)), 1, 31)
out <- file.path(DATA_DIR, paste0("contamination_", PREFIX, "IPF.xlsx"))
write_xlsx(sheets, out)
message("Wrote ", basename(out), " (", nrow(summ), " genes)")
