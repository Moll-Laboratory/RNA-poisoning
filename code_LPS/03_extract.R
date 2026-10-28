# =============================================================================
# Script 03 (LPS): The one heavy pass over a Seurat object. Run once per arm.
# =============================================================================
# Opens one object, squeezes everything the later steps need into small cached
# files, and exits, so 04_ and 05_ never touch a big object (6.3 GB ceiling).
#
# Writes to data_LPS/cache/:
#   genecounts_<ARM>.rds  per-gene total UMI counts
#   cells_<ARM>.rds       one row per cell: UMAP coords, metadata, marker expression
#   ctmeans_<ARM>.rds     mean expression and % expressing, per gene per cell type
#   degs_<ARM>.rds        per cell type and timepoint, every gene tested vs Control
#   markers.rds           the canonical marker list, so 05_ needs no copy of it
#
# ctmeans is the one addition over the bleomycin script. It is what lets 04_ ask
# where a gene is actually expressed: a DEG called in T cells whose expression
# sits almost entirely in macrophages looks like ambient RNA regardless of what
# the correction does to it.
# =============================================================================

ARM <- "decontx"   # "none" | "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")   # override for batch runs

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(future)
})

# PrepSCTFindMarkers calls future internally; an outer multisession plan causes
# nested-future errors and would serialise the whole object per worker.
plan(sequential)
options(future.globals.maxSize = Inf)

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_LPS")
CACHE_DIR <- file.path(DATA_DIR, "cache")
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

stopifnot(ARM %in% c("none", "decontx"))
IN_RDS <- paste0("seurat_", ARM, ".rds")

# Canonical lineage markers - used ONLY for the dot plot that lets a reviewer
# check the SingleR calls, never for annotation itself. Ptprc (CD45) is included
# deliberately: this is a CD45-sorted library, so a cluster negative for it is a
# sorting impurity rather than an immune population.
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

message("=== Extracting LPS arm: ", ARM, " ===")
obj <- readRDS(file.path(DATA_DIR, IN_RDS))
message("Loaded ", ncol(obj), " cells x ", nrow(obj), " genes")


# --- 1. Per-gene total counts ----------------------------------------------
# The RNA assay stays split one layer per sample. rowSums each layer and add:
# JoinLayers() would copy the whole matrix and can blow the RAM ceiling.

rna    <- obj[["RNA"]]
gene_counts <- setNames(numeric(nrow(rna)), rownames(rna))

for (l in Layers(rna, search = "counts")) {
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
  cell       = colnames(obj),
  UMAP_1     = Embeddings(obj, "umap")[, 1],
  UMAP_2     = Embeddings(obj, "umap")[, 2],
  cell_type  = obj$cell_type,
  condition  = obj$condition,
  timepoint  = obj$timepoint,
  sample_id  = obj$sample_id,
  cluster    = obj$seurat_clusters,
  nFeature   = obj$nFeature_RNA,
  percent.mt = obj$percent.mt,
  stringsAsFactors = FALSE
)
if ("decontx_theta" %in% colnames(obj@meta.data))
  cells$decontx_theta <- obj@meta.data$decontx_theta
cells <- cbind(cells, expr)

saveRDS(cells, file.path(CACHE_DIR, paste0("cells_", ARM, ".rds")))
message("Cell frame cached (", nrow(cells), " cells, ", length(genes), " genes)")
rm(expr); gc()


# --- 3. Expression per cell type, every gene --------------------------------
# Mean SCT-normalised expression and % of cells expressing, per cell type. Small
# (genes x cell types), and it is the reference 04_ uses to decide which lineage
# a gene really belongs to.

sct     <- GetAssayData(obj, assay = "SCT", layer = "data")
ct_vec  <- as.character(obj$cell_type)
ct_ids  <- sort(unique(ct_vec))

ct_mean <- sapply(ct_ids, function(ct) Matrix::rowMeans(sct[, ct_vec == ct, drop = FALSE]))
ct_pct  <- sapply(ct_ids, function(ct) Matrix::rowMeans(sct[, ct_vec == ct, drop = FALSE] > 0))
rownames(ct_mean) <- rownames(ct_pct) <- rownames(sct)

saveRDS(list(mean = ct_mean, pct = ct_pct, n_cells = table(ct_vec)),
        file.path(CACHE_DIR, paste0("ctmeans_", ARM, ".rds")))
message("Per-cell-type expression cached (", nrow(ct_mean), " genes x ", ncol(ct_mean), " cell types)")
rm(sct, ct_mean, ct_pct); gc()


# --- 4. DEGs, every cell type, each LPS timepoint vs Control ----------------
# PrepSCTFindMarkers is required before any FindMarkers on an SCT-integrated
# object; it recorrects counts across the per-sample SCT models.

obj <- PrepSCTFindMarkers(obj, verbose = TRUE)
gc()

Idents(obj) <- "cell_type"
MIN_CELLS <- 30   # below this a Wilcoxon test is not worth reporting

deg_list <- list()

for (ct in sort(unique(obj$cell_type))) {
  for (tp in c("D03", "D06", "D15")) {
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

    de$gene       <- rownames(de)
    de$cell_type  <- ct
    de$timepoint  <- tp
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
message("Next: run the other arm, then 03b_ambient_profile.R")
