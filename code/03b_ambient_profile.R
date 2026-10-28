# =============================================================================
# Script 03b: Ambient profile - how many counts the correction removed per gene.
# =============================================================================
# Run after 03_extract.R has cached all arms, once per correction arm.
#
# This has to be its own pass because the subtraction is only valid on cells
# present in BOTH arms. Each arm was QC-filtered independently, so the objects
# share only 96-98% of barcodes; subtracting whole-object gene totals measures
# the difference in cell composition as much as the correction, and for SoupX
# (which kept MORE cells than the baseline) it inverts the ranking into noise.
# Restricted to shared barcodes, uncorrected minus corrected is exactly the
# number of counts the method removed from those cells.
#
# Writes data/ambient_profile_<ARM>.rds: gene, removed, fraction, cum_share, rank.
# =============================================================================

ARM <- "decontx"   # "decontx" | "soupx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data")
CACHE_DIR <- file.path(DATA_DIR, "cache")

RDS <- c(none = "seurat_no_soupx.rds", decontx = "seurat_with_decontx.rds",
         soupx = "seurat_with_soupx.rds")

# Shared barcodes come from the small cell frames, so no object is needed yet.
cells_none <- readRDS(file.path(CACHE_DIR, "cells_none.rds"))
bc_none <- cells_none$cell
bc_arm  <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))$cell
shared  <- intersect(bc_none, bc_arm)

# Cell type of each shared barcode, from the UNCORRECTED arm, so both arms are
# summed over identical groups. This gives the per-lineage view of the soup:
# what the correction removed from T cells, from B cells, and so on.
ct_of <- setNames(as.character(cells_none$cell_type), bc_none)[shared]
CT    <- sort(unique(ct_of))

message(sprintf("Arm %s: %d shared barcodes (%.1f%% of uncorrected, %.1f%% of corrected)",
                ARM, length(shared),
                100 * length(shared) / length(bc_none),
                100 * length(shared) / length(bc_arm)))
stopifnot(length(shared) > 0.9 * min(length(bc_none), length(bc_arm)))

# Per-gene counts over the shared cells only, split by cell type (genes x types).
# One object in memory at a time.
gene_counts_shared <- function(arm) {
  obj <- readRDS(file.path(DATA_DIR, RDS[arm]))
  rna <- obj[["RNA"]]
  out <- matrix(0, nrow(rna), length(CT), dimnames = list(rownames(rna), CT))

  for (l in Layers(rna, search = "counts")) {
    m    <- LayerData(rna, layer = l)
    keep <- intersect(colnames(m), shared)
    if (!length(keep)) next
    # Cells x cell-types indicator: one sparse product sums every type at once.
    ind <- Matrix::sparseMatrix(i = seq_along(keep), j = match(ct_of[keep], CT), x = 1,
                                dims = c(length(keep), length(CT)))
    out[rownames(m), ] <- out[rownames(m), ] + as.matrix(m[, keep, drop = FALSE] %*% ind)
  }
  rm(obj, rna, m); gc()
  out
}

message("Summing uncorrected counts...")
ct_none <- gene_counts_shared("none")
message("Summing ", ARM, " counts...")
ct_arm  <- gene_counts_shared(ARM)

# Pad both to the same genes (a gene can drop out of one arm's object).
genes <- union(rownames(ct_none), rownames(ct_arm))
pad   <- function(x) { y <- matrix(0, length(genes), ncol(x), dimnames = list(genes, colnames(x)))
                       y[rownames(x), ] <- x; y }
ct_none <- pad(ct_none); ct_arm <- pad(ct_arm)

# Whole-soup profile = totals over all cell types; per-type profile kept too.
gc_none <- rowSums(ct_none)
removed <- pmax(0, gc_none - rowSums(ct_arm))
saveRDS(list(removed = pmax(ct_none - ct_arm, 0), total_before = ct_none,   # matrix first: pmax keeps its dims
             n_cells = table(ct_of)),
        file.path(DATA_DIR, paste0("ambient_by_celltype_", ARM, ".rds")))

ambient <- data.frame(gene = genes, removed = as.numeric(removed),
                      stringsAsFactors = FALSE)
ambient <- ambient[order(-ambient$removed), ]
ambient$fraction  <- ambient$removed / sum(ambient$removed)
ambient$cum_share <- cumsum(ambient$fraction)
ambient$rank      <- seq_len(nrow(ambient))

saveRDS(ambient, file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))

message(sprintf("\nRemoved %s of %s counts (%.1f%%)",
                format(sum(ambient$removed), big.mark = ","),
                format(sum(gc_none), big.mark = ","),
                100 * sum(ambient$removed) / sum(gc_none)))
message("Top 25: ", paste(head(ambient$gene, 25), collapse = ", "))
message("Next: 04_contamination.R with ARM = \"", ARM, "\"")
