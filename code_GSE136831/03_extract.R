# =============================================================================
# Script 03 (GSE136831): The one heavy pass over a Seurat object, per arm.
# =============================================================================
# Same idea as the mouse 03_extract.R: open one ~3-4 GB object, write small
# caches, exit. The contrast here is IPF vs Control per cell type (no timepoints).
#
# Writes to data_GSE136831/cache/:
#   cells_<ARM>.rds    one row per cell: UMAP, metadata, marker expression
#   degs_<ARM>.rds     per cell type, IPF vs Control, every gene tested
#   markers.rds        canonical human markers for the supplementary dot plot
# =============================================================================

ARM <- "decontx"   # "none" | "decontx" | "soupx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(future)
})
plan(sequential)   # PrepSCTFindMarkers uses future internally
# future refuses "globals" over 500 MiB even under a sequential plan, where nothing
# is actually copied to a worker. This object's 10 SCT models total ~4 GiB.
options(future.globals.maxSize = Inf)

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_GSE136831")
CACHE_DIR <- file.path(DATA_DIR, "cache")
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

# Canonical markers - ONLY for the dot plot that checks the authors' labels.
# Genes that turn up as contamination (SPP1, APOE, C1Q*) are deliberately NOT
# used as markers, so the check cannot be circular. PTPRC flags non-immune cells.
MARKERS <- list(
  `B cells`       = c("MS4A1", "CD79A", "CD19"),
  `Plasma cells`  = c("JCHAIN", "MZB1"),
  `T cells`       = c("CD3D", "CD3E", "CD4", "CD8A"),
  `NK cells`      = c("NKG7", "GNLY", "KLRD1"),
  ILC             = c("IL7R", "KLRB1"),
  Monocytes       = c("CD14", "FCGR3A", "VCAN"),
  Macrophages     = c("CD68", "CD163", "CSF1R"),
  `Alveolar macrophages` = c("MARCO", "FABP4", "PPARG"),
  DC              = c("CD1C", "CLEC9A", "FCER1A"),
  pDC             = c("LILRA4", "IL3RA"),
  `Mast cells`    = c("TPSAB1", "CPA3", "KIT"),
  Epithelial      = c("EPCAM", "SFTPC", "KRT5"),
  Endothelial     = c("PECAM1", "VWF", "CLDN5"),
  Stromal         = c("COL1A1", "DCN", "ACTA2"),
  `Pan-immune`    = "PTPRC"
)
saveRDS(MARKERS, file.path(CACHE_DIR, "markers.rds"))

FOCUS <- c("SPP1", "GPNMB", "FABP5", "APOE", "CD74", "LYZ", "C1QB", "CCL18")

message("=== Extracting arm: ", ARM, " ===")
obj <- readRDS(file.path(DATA_DIR, paste0("seurat_", ARM, ".rds")))
message("Loaded ", ncol(obj), " cells x ", nrow(obj), " genes")


# --- 1. Cell-level frame ----------------------------------------------------

genes <- intersect(unique(c(unlist(MARKERS), FOCUS)), rownames(obj))
expr  <- FetchData(obj, vars = genes, layer = "data")

cells <- data.frame(
  cell       = colnames(obj),
  UMAP_1     = Embeddings(obj, "umap")[, 1],
  UMAP_2     = Embeddings(obj, "umap")[, 2],
  cell_type  = obj$cell_type,
  identity   = obj$identity,
  condition  = as.character(obj$condition),
  subject    = obj$subject,
  library    = obj$library,
  nFeature   = obj$nFeature_RNA,
  percent.mt = obj$percent.mt,
  stringsAsFactors = FALSE)
for (mcol in c("decontx_theta", "soupx_rho")) {
  if (mcol %in% colnames(obj@meta.data)) cells[[mcol]] <- obj@meta.data[[mcol]]
}
cells <- cbind(cells, expr)
saveRDS(cells, file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
message("Cell frame cached (", nrow(cells), " cells)")
rm(expr); gc()


# --- 2. DEGs: IPF vs Control, every cell type -------------------------------

obj <- PrepSCTFindMarkers(obj, verbose = FALSE)
gc()

Idents(obj) <- "cell_type"
MIN_CELLS <- 30
deg_list <- list()

for (ct in sort(unique(obj$cell_type))) {
  n1 <- sum(obj$cell_type == ct & obj$condition == "IPF")
  n2 <- sum(obj$cell_type == ct & obj$condition == "Control")
  if (n1 < MIN_CELLS || n2 < MIN_CELLS) {
    message(sprintf("  skip %-22s (n = %d vs %d)", ct, n1, n2)); next
  }
  de <- tryCatch(
    FindMarkers(obj, assay = "SCT", group.by = "condition", subset.ident = ct,
                ident.1 = "IPF", ident.2 = "Control",
                logfc.threshold = 0, min.pct = 0.01, recorrect_umi = FALSE, verbose = FALSE),
    error = function(e) { message("  FAIL ", ct, ": ", conditionMessage(e)); NULL })
  if (is.null(de) || nrow(de) == 0) next

  de$gene <- rownames(de); de$cell_type <- ct; de$contrast <- "IPF"
  de$n_cells_ipf <- n1; de$n_cells_ctrl <- n2
  deg_list[[ct]] <- de
  message(sprintf("  %-22s %d genes tested (n = %d vs %d)", ct, nrow(de), n1, n2))
}

degs <- do.call(rbind, deg_list); rownames(degs) <- NULL
saveRDS(degs, file.path(CACHE_DIR, paste0("degs_", ARM, ".rds")))
message("DEG table cached: ", length(deg_list), " cell types")
