# =============================================================================
# Script 03b (GSE136831): Ambient profile - counts removed per gene, per arm.
# =============================================================================
# Here all three arms share IDENTICAL cells (QC ran once, before correction), so
# uncorrected minus corrected is exactly what the method removed. The shared-
# barcode check is kept anyway and should report 100%.
#
# Writes data_GSE136831/ambient_profile_<ARM>.rds: gene, removed, fraction, cum_share, rank.
# =============================================================================

ARM <- "decontx"   # "decontx" | "soupx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_GSE136831")
CACHE_DIR <- file.path(DATA_DIR, "cache")

cells_none <- readRDS(file.path(CACHE_DIR, "cells_none.rds"))
bc_none <- cells_none$cell
bc_arm  <- readRDS(file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))$cell
shared  <- intersect(bc_none, bc_arm)
message(sprintf("Arm %s: %d shared barcodes (%.1f%% of uncorrected)",
                ARM, length(shared), 100 * length(shared) / length(bc_none)))

# Cell type of each shared barcode (the authors' labels, identical across arms):
# gives the per-lineage view of the soup - what was removed from T cells, etc.
ct_of <- setNames(as.character(cells_none$cell_type), bc_none)[shared]
CT    <- sort(unique(ct_of))

# Per-gene counts over shared cells, split by cell type (genes x types).
# One object in memory at a time.
gene_counts <- function(arm) {
  obj <- readRDS(file.path(DATA_DIR, paste0("seurat_", arm, ".rds")))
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
  rm(obj, rna); gc()
  out
}

ct_none <- gene_counts("none")
ct_arm  <- gene_counts(ARM)

# Pad both to the same genes (a gene can drop out of one arm's object).
genes <- union(rownames(ct_none), rownames(ct_arm))
pad   <- function(x) { y <- matrix(0, length(genes), ncol(x), dimnames = list(genes, colnames(x)))
                       y[rownames(x), ] <- x; y }
ct_none <- pad(ct_none); ct_arm <- pad(ct_arm)
saveRDS(list(removed = pmax(ct_none - ct_arm, 0), total_before = ct_none,   # matrix first: pmax keeps its dims
             n_cells = table(ct_of)),
        file.path(DATA_DIR, paste0("ambient_by_celltype_", ARM, ".rds")))

gc_none <- rowSums(ct_none)
ambient <- data.frame(gene = genes, removed = pmax(0, gc_none - rowSums(ct_arm)),
                      stringsAsFactors = FALSE)
ambient <- ambient[order(-ambient$removed), ]
ambient$fraction  <- ambient$removed / sum(ambient$removed)
ambient$cum_share <- cumsum(ambient$fraction)
ambient$rank      <- seq_len(nrow(ambient))
saveRDS(ambient, file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))

message(sprintf("Removed %.1f%% of all counts", 100 * sum(ambient$removed) / sum(gc_none)))
message("Top 25: ", paste(head(ambient$gene, 25), collapse = ", "))
