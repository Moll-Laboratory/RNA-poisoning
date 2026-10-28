# =============================================================================
# Script 04 (LPS): Contamination gene sets, lineage attribution, Excel workbook.
# =============================================================================
# Works only on the small caches from 03_extract.R - no Seurat object is loaded.
#
# Two independent flags are put on every up-DEG, because they fail in different
# ways and agreeing is the whole point:
#
#   (1) REMOVED BY DECONTX - the definition used throughout this project:
#       significantly UP vs Control before correction, not significant after,
#       and in the ambient set (genes covering the top 80% of removed counts).
#       Depends entirely on the correction being right.
#
#   (2) LINEAGE-FOREIGN - correction-free: the gene's expression across cell
#       types is dominated by some OTHER lineage (that lineage's mean is at
#       least FOREIGN_RATIO times higher than this one's). A T-cell DEG whose
#       expression lives in macrophages looks like soup whatever DecontX does.
#
# Nothing is hard-coded: Spp1 and Gpnmb have to earn their place in both.
#
# Writes to data_LPS/:
#   contamination_sets_<ARM>.rds  classified sets (05_figures.R labels from this)
#   contamination_LPS_<ARM>.xlsx  gene tables, lineage attribution, burden table
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages(library(writexl))

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_LPS")
CACHE_DIR <- file.path(DATA_DIR, "cache")

LFC_CUT       <- 0.58   # log2(1.5)
PADJ_CUT      <- 0.05
AMBIENT_CUM   <- 0.80   # ambient set = genes covering this share of removed counts
FOREIGN_RATIO <- 3      # dominant lineage must express a gene this much higher
TIMEPOINTS    <- c("D03", "D06", "D15")


# --- 1. Ambient set ---------------------------------------------------------

ambient <- readRDS(file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))
ambient_set <- ambient$gene[ambient$cum_share <= AMBIENT_CUM]
message(sprintf("Ambient set: %d genes cover %.0f%% of removed counts",
                length(ambient_set), 100 * AMBIENT_CUM))
message(sprintf("  top 10 = %.1f%% | top 50 = %.1f%% | top 100 = %.1f%% of soup",
                100 * ambient$cum_share[10], 100 * ambient$cum_share[50],
                100 * ambient$cum_share[100]))
message("  top 25: ", paste(head(ambient$gene, 25), collapse = ", "))

# Where the genes of interest land - reported, never assumed.
for (g in c("Spp1", "Gpnmb", "Ccl6", "Fabp5", "Apoe", "Cd74", "Lyz2")) {
  r <- ambient$rank[ambient$gene == g]
  message(sprintf("  %-6s rank %-6s %s", g,
                  if (length(r)) r else "NA",
                  if (length(r) && g %in% ambient_set) "(in ambient set)" else "(NOT in set)"))
}


# --- 2. Lineage attribution --------------------------------------------------
# Which cell type does each gene actually belong to? Answered on the UNCORRECTED
# data, so the flag cannot inherit anything from the correction.

ctm     <- readRDS(file.path(CACHE_DIR, "ctmeans_none.rds"))
ct_mean <- ctm$mean

top_lineage  <- colnames(ct_mean)[max.col(ct_mean, ties.method = "first")]
top_value    <- ct_mean[cbind(seq_len(nrow(ct_mean)), max.col(ct_mean, ties.method = "first"))]
names(top_lineage) <- names(top_value) <- rownames(ct_mean)

# Expression share of the dominant lineage, a 0-1 measure of how lineage-specific
# a gene is (1 = expressed in one cell type only).
row_tot      <- rowSums(ct_mean)
top_share    <- ifelse(row_tot > 0, top_value / row_tot, 0)


# --- 3. Classify every up-DEG ------------------------------------------------

deg_none <- readRDS(file.path(CACHE_DIR, "degs_none.rds"))
deg_arm  <- readRDS(file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))

# Each arm was clustered and annotated on its own, so a cell type tested before
# correction may be missing after it. Every gene of such a cell type would then
# count as "no longer significant" for the wrong reason - report it loudly.
only_before <- setdiff(unique(deg_none$cell_type), unique(deg_arm$cell_type))
if (length(only_before))
  message("WARNING: tested before but not after correction: ",
          paste(only_before, collapse = ", "),
          " - contamination calls for these cell types are not interpretable")

key <- function(d) paste(d$cell_type, d$timepoint, d$gene, sep = "|")
deg_none$key <- key(deg_none)
deg_arm$key  <- key(deg_arm)

m <- merge(deg_none[, c("key", "cell_type", "timepoint", "gene",
                        "avg_log2FC", "p_val_adj", "pct.1", "pct.2", "n_cells_tp")],
           deg_arm[, c("key", "avg_log2FC", "p_val_adj")],
           by = "key", suffixes = c("_before", "_after"), all.x = TRUE)

# A gene missing from the corrected table was not testable after correction,
# which counts as "no longer significant".
m$avg_log2FC_after[is.na(m$avg_log2FC_after)] <- 0
m$p_val_adj_after[is.na(m$p_val_adj_after)]   <- 1

m$sig_before <- m$p_val_adj_before < PADJ_CUT & m$avg_log2FC_before >  LFC_CUT
m$sig_after  <- m$p_val_adj_after  < PADJ_CUT & abs(m$avg_log2FC_after) > LFC_CUT

up <- m[m$sig_before, ]   # every gene significantly up before correction

# Flag (1): the correction took it away, and it is part of the soup.
up$removed_by_decontx <- !up$sig_after & up$gene %in% ambient_set

# Flag (2): correction-free. The gene belongs to another lineage.
own  <- ct_mean[cbind(match(up$gene, rownames(ct_mean)), match(up$cell_type, colnames(ct_mean)))]
up$source_lineage  <- top_lineage[up$gene]
up$source_mean     <- round(top_value[up$gene], 3)
up$own_mean        <- round(own, 3)
up$lineage_ratio   <- round(ifelse(own > 0, top_value[up$gene] / own, Inf), 2)
up$source_share    <- round(top_share[up$gene], 3)
up$lineage_foreign <- up$source_lineage != up$cell_type & up$lineage_ratio >= FOREIGN_RATIO
up$lineage_foreign[is.na(up$lineage_foreign)] <- FALSE   # gene absent from ctmeans

message(sprintf("\nUp-DEGs before correction: %d (cell type x timepoint x gene)", nrow(up)))
message(sprintf("  removed by %s and in ambient set : %d", ARM, sum(up$removed_by_decontx)))
message(sprintf("  lineage-foreign (>= %dx elsewhere) : %d", FOREIGN_RATIO, sum(up$lineage_foreign)))
message(sprintf("  both flags                         : %d",
                sum(up$removed_by_decontx & up$lineage_foreign)))

contam <- data.frame(
  gene             = up$gene,
  cell_type        = up$cell_type,
  timepoint        = up$timepoint,
  log2FC_before    = round(up$avg_log2FC_before, 3),
  padj_before      = up$p_val_adj_before,
  log2FC_after     = round(up$avg_log2FC_after, 3),
  padj_after       = up$p_val_adj_after,
  pct_in_celltype  = round(up$pct.1, 3),
  n_cells          = up$n_cells_tp,
  removed_by_decontx = up$removed_by_decontx,
  lineage_foreign  = up$lineage_foreign,
  source_lineage   = up$source_lineage,
  lineage_ratio    = up$lineage_ratio,
  source_share     = up$source_share,
  ambient_rank     = ambient$rank[match(up$gene, ambient$gene)],
  ambient_fraction = signif(ambient$fraction[match(up$gene, ambient$gene)], 3),
  stringsAsFactors = FALSE
)
contam <- contam[order(contam$timepoint, contam$cell_type, contam$ambient_rank), ]

# The strict set, same definition as the bleomycin and human analyses.
strict <- contam[contam$removed_by_decontx, ]
message(sprintf("\nContamination calls (strict): %s",
                paste(sprintf("%s = %d", TIMEPOINTS,
                              sapply(TIMEPOINTS, function(t) sum(strict$timepoint == t))),
                      collapse = ", ")))


# --- 4. Artefact burden per cell type ----------------------------------------
# Share of each lineage's up-DEGs that are artefacts. In bleomycin and in human
# IPF the source lineages (myeloid) came out lowest - that is the pattern this
# dataset is meant to test.

burden <- do.call(rbind, lapply(split(contam, list(contam$cell_type, contam$timepoint), drop = TRUE),
  function(d) data.frame(
    cell_type      = d$cell_type[1],
    timepoint      = d$timepoint[1],
    n_up_degs      = nrow(d),
    n_removed      = sum(d$removed_by_decontx),
    pct_removed    = round(100 * mean(d$removed_by_decontx), 1),
    n_foreign      = sum(d$lineage_foreign),
    pct_foreign    = round(100 * mean(d$lineage_foreign), 1),
    n_both         = sum(d$removed_by_decontx & d$lineage_foreign),
    stringsAsFactors = FALSE)))
burden <- burden[order(burden$timepoint, -burden$pct_removed), ]
rownames(burden) <- NULL

message("\nArtefact burden per cell type:")
print(burden, row.names = FALSE)


# --- 5. Where is the soup coming from? ---------------------------------------
# Source lineage of the artefact genes, counted over cell types that are NOT
# that lineage. This is the "which cells does it come from" answer.

sources <- do.call(rbind, lapply(split(contam[contam$lineage_foreign, ],
                                       contam$source_lineage[contam$lineage_foreign]),
  function(d) data.frame(
    source_lineage  = d$source_lineage[1],
    n_calls         = nrow(d),
    n_genes         = length(unique(d$gene)),
    n_recipient_cts = length(unique(d$cell_type)),
    also_removed    = sum(d$removed_by_decontx),
    top_genes       = paste(head(unique(d$gene[order(d$ambient_rank)]), 12), collapse = ", "),
    stringsAsFactors = FALSE)))
sources <- sources[order(-sources$n_calls), ]
rownames(sources) <- NULL

message("\nSource lineage of the lineage-foreign DEGs:")
print(sources[, c("source_lineage", "n_calls", "n_genes", "n_recipient_cts", "also_removed")],
      row.names = FALSE)


# --- 6. Gene-level summaries and the workbook --------------------------------

summarise_genes <- function(df) {
  if (nrow(df) == 0) return(data.frame())
  s <- do.call(rbind, lapply(split(df, df$gene), function(d) data.frame(
    gene              = d$gene[1],
    n_cell_types      = nrow(d),
    cell_types        = paste(sort(unique(d$cell_type)), collapse = "; "),
    source_lineage    = d$source_lineage[1],
    lineage_foreign   = any(d$lineage_foreign),
    removed_by_decontx = any(d$removed_by_decontx),
    max_log2FC_before = max(d$log2FC_before),
    min_padj_before   = min(d$padj_before),
    ambient_rank      = d$ambient_rank[1],
    ambient_fraction  = d$ambient_fraction[1],
    stringsAsFactors  = FALSE)))
  s[order(-s$n_cell_types, s$ambient_rank), ]
}

# Shared = the same gene in the same cell type at both timepoints: the
# reproducible calls.
per_tp <- lapply(setNames(TIMEPOINTS, TIMEPOINTS), function(t) strict[strict$timepoint == t, ])

# With three timepoints, "shared" = the same gene in the same cell type at two or
# more of them. Requiring all three would be dominated by D15, which has n = 2
# samples and far fewer testable cells.
call_keys   <- lapply(per_tp, function(d) unique(paste(d$gene, d$cell_type)))
key_counts  <- table(unlist(call_keys))
shared_keys <- names(key_counts)[key_counts >= 2]
shared      <- strict[paste(strict$gene, strict$cell_type) %in% shared_keys, ]

sets <- c(list(all_up = contam, strict = strict), per_tp, list(shared = shared,
             foreign = contam[contam$lineage_foreign, ],
             burden = burden, sources = sources, ambient_set = ambient_set,
             label_genes = sort(unique(shared$gene))))
saveRDS(sets, file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))

sheets <- list(
  genes_ranked   = summarise_genes(strict),
  burden         = burden,
  source_lineage = sources,
  strict_calls   = strict,
  foreign_calls  = contam[contam$lineage_foreign, ],
  all_up_degs    = contam)
sheets <- sheets[sapply(sheets, nrow) > 0]
xlsx <- file.path(DATA_DIR, paste0("contamination_LPS_", ARM, ".xlsx"))
write_xlsx(sheets, xlsx)
message("\nWrote ", xlsx, " (", length(sheets), " sheets)")
message("Next: 04b_pathways.R with ARM = \"", ARM, "\"")
