# =============================================================================
# Script 03: The one heavy pass over a Seurat object. Run once per arm.
# =============================================================================
# Each Seurat object is ~3.4 GB in RAM and the machine has 6.3 GB, so only one
# can ever be open. This script opens one, squeezes everything later steps need
# into small cached files, and exits. 04_ and 05_ then never touch a big object.
#
# Writes to data/cache/:
#   genecounts_<ARM>.rds  per-gene total UMI counts (for the ambient profile)
#   cells_<ARM>.rds       one row per cell: UMAP coords, metadata, marker expression
#   degs_<ARM>.rds        per cell type and timepoint, every gene tested vs Control
#   markers.rds           the canonical marker list, so 05_ needs no copy of it
# =============================================================================

ARM <- "decontx"   # "none" | "decontx" | "soupx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")   # override for batch runs

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(future)
})

# PrepSCTFindMarkers calls future internally; an outer multisession plan causes
# nested-future errors and would serialise the whole object per worker.
plan(sequential)

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data")
CACHE_DIR <- file.path(DATA_DIR, "cache")
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

IN_RDS <- c(none    = "seurat_no_soupx.rds",
            decontx = "seurat_with_decontx.rds",
            soupx   = "seurat_with_soupx.rds")[ARM]
stopifnot(!is.na(IN_RDS))

# Canonical lineage markers - used ONLY for the supplementary dot plot that lets
# a reviewer check the SingleR calls, never for annotation itself. Ptprc (CD45)
# is included deliberately: this is a CD45-sorted library, so any cluster
# negative for it is a sorting impurity rather than an immune population.
MARKERS <- list(
  `B cells`     = c("Cd19", "Ms4a1", "Cd79a", "Cd79b"),
  `T cells`     = c("Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a"),
  NKT           = c("Zbtb16", "Klrb1c"),
  `NK cells`    = c("Ncr1", "Gzmb", "Nkg7"),
  Monocytes     = c("Ly6c2", "Ccr2", "Fcgr1", "Itgam"),
  Macrophages   = c("Lyz2", "Mrc1", "Fabp4", "Marco"),
  DC            = c("Itgax", "Flt3", "H2-Ab1", "Zbtb46"),
  Neutrophils   = c("S100a8", "S100a9", "Ly6g", "Ngp"),
  Basophils     = c("Mcpt8", "Cd200r3"),
  `Endothelial cells` = c("Pecam1", "Cdh5", "Cldn5"),
  Fibroblasts   = c("Col1a1", "Dcn", "Pdgfra"),
  `Pan-immune`  = "Ptprc"
)
saveRDS(MARKERS, file.path(CACHE_DIR, "markers.rds"))

# Genes the figures follow by name, on top of the markers.
FOCUS <- c("Spp1", "Gpnmb", "Ccl6", "Fabp5", "Apoe", "Cd74", "Lyz2")

message("=== Extracting arm: ", ARM, " ===")
obj <- readRDS(file.path(DATA_DIR, IN_RDS))
message("Loaded ", ncol(obj), " cells x ", nrow(obj), " genes")


# --- 1. Per-gene total counts ----------------------------------------------
# The RNA assay stays split one layer per sample. rowSums each layer and add:
# JoinLayers() would copy the whole matrix and can blow the RAM ceiling.

rna    <- obj[["RNA"]]
layers <- Layers(rna, search = "counts")
gene_counts <- setNames(numeric(nrow(rna)), rownames(rna))

for (l in layers) {
  m <- LayerData(rna, layer = l)
  gene_counts[rownames(m)] <- gene_counts[rownames(m)] + Matrix::rowSums(m)
}
saveRDS(gene_counts, file.path(CACHE_DIR, paste0("genecounts_", ARM, ".rds")))
message("Gene counts cached (total UMIs: ", format(sum(gene_counts), big.mark = ","), ")")
rm(rna, m); gc()


# --- 2. Cell-level frame ----------------------------------------------------
# Everything the UMAP, violin and dot-plot panels need, with no big object.

genes <- intersect(unique(c(unlist(MARKERS), FOCUS)), rownames(obj))
expr  <- FetchData(obj, vars = genes, layer = "data")   # SCT log-normalised

cells <- data.frame(
  cell      = colnames(obj),
  UMAP_1    = Embeddings(obj, "umap")[, 1],
  UMAP_2    = Embeddings(obj, "umap")[, 2],
  cell_type = obj$cell_type,
  condition = obj$condition,
  timepoint = obj$timepoint,
  sample_id = obj$sample_id,
  cluster   = obj$seurat_clusters,
  nFeature  = obj$nFeature_RNA,
  percent.mt = obj$percent.mt,
  stringsAsFactors = FALSE
)
# Per-cell contamination estimate, whichever arm produced one.
for (mcol in c("decontx_theta", "soupx_rho")) {
  if (mcol %in% colnames(obj@meta.data)) cells[[mcol]] <- obj@meta.data[[mcol]]
}
cells <- cbind(cells, expr)

saveRDS(cells, file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
message("Cell frame cached (", nrow(cells), " cells, ", length(genes), " genes)")
rm(expr); gc()


# --- 3. DEGs, every cell type, D07 and D14 vs Control ----------------------
# Required before any FindMarkers on an SCT-integrated object; it recorrects
# counts across the per-sample SCT models.

obj <- PrepSCTFindMarkers(obj, verbose = TRUE)
gc()

Idents(obj) <- "cell_type"
MIN_CELLS <- 30   # below this a Wilcoxon test is not worth reporting

deg_list <- list()

for (ct in sort(unique(obj$cell_type))) {
  for (tp in c("D07", "D14")) {
    n1 <- sum(obj$cell_type == ct & obj$timepoint == tp)
    n2 <- sum(obj$cell_type == ct & obj$timepoint == "D00")
    if (n1 < MIN_CELLS || n2 < MIN_CELLS) {
      message(sprintf("  skip %-18s %s (n = %d vs %d)", ct, tp, n1, n2))
      next
    }

    de <- tryCatch(
      FindMarkers(obj, assay = "SCT", group.by = "timepoint", subset.ident = ct,
                  ident.1 = tp, ident.2 = "D00",
                  logfc.threshold = 0, min.pct = 0.01,
                  recorrect_umi = FALSE,   # already done above, object is subset
                  verbose = FALSE),
      error = function(e) { message("  FAIL ", ct, " ", tp, ": ", conditionMessage(e)); NULL })

    if (is.null(de) || nrow(de) == 0) next

    de$gene      <- rownames(de)
    de$cell_type <- ct
    de$timepoint <- tp
    de$n_cells_tp <- n1
    de$n_cells_d0 <- n2
    deg_list[[paste(ct, tp)]] <- de
    message(sprintf("  %-18s %s: %d genes tested (n = %d vs %d)", ct, tp, nrow(de), n1, n2))
  }
}

degs <- do.call(rbind, deg_list)
rownames(degs) <- NULL
saveRDS(degs, file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))

message("\nDEG table cached: ", nrow(degs), " rows across ",
        length(deg_list), " cell-type x timepoint contrasts")
message("Next: rerun this script for the other arms, then 04_contamination.R")
