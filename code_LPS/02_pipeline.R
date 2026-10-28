# =============================================================================
# Script 02 (LPS): One pipeline, two correction arms.
# =============================================================================
# QC -> ambient correction -> SCTransform v2 -> Harmony -> UMAP -> SingleR.
# Set CORRECTION below (or pass it as an env var) and run once per arm.
#
#   "none"    baseline, no ambient correction  -> seurat_none.rds
#   "decontx" DecontX (the primary method)     -> seurat_decontx.rds
#
# SoupX is deliberately not run here: the bleomycin analysis already showed the
# two methods agree on the soup, and this dataset is a supplementary check.
#
# One thing differs from the bleomycin pipeline: QC runs on the UNCORRECTED
# counts only, and both arms are then built from that identical cell and gene
# set. In the bleomycin run each arm was filtered independently, which left the
# arms sharing only 96-98% of barcodes and forced 03b to restrict the ambient
# profile to shared cells. Here the subtraction is exact by construction (the
# same fix the human dataset uses).
# =============================================================================

CORRECTION <- "decontx"   # "none" | "decontx"
if (nzchar(Sys.getenv("CORRECTION"))) CORRECTION <- Sys.getenv("CORRECTION")

suppressPackageStartupMessages({
  library(Seurat)          # must be explicit: lazy S4 auto-load breaks RcppAnnoy
  library(harmony)
  library(celda)           # decontX
  library(SingleR)
  library(celldex)
  library(BiocParallel)
  library(SingleCellExperiment)
  library(ggplot2)
  library(Matrix)
})

set.seed(42)

BASE_DIR    <- "E:/solo-project-rna-contamination"
DATA_DIR    <- file.path(BASE_DIR, "data_LPS", "raw_counts")
OUTPUT_DIR  <- file.path(BASE_DIR, "data_LPS")
FIGURES_DIR <- file.path(BASE_DIR, "figures_LPS")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_RDS <- paste0("seurat_", CORRECTION, ".rds")
stopifnot(CORRECTION %in% c("none", "decontx"))

samples <- readRDS(file.path(DATA_DIR, "sample_metadata.rds"))
message("=== LPS pipeline: correction = ", CORRECTION, " ===")

# scDblFinder calls from 02a_doublets.R: the same barcodes are dropped in every arm.
doublets <- readRDS(file.path(OUTPUT_DIR, "doublets.rds"))
doublets <- doublets[doublets$class == "doublet", ]


# --- Gene symbols ----------------------------------------------------------
# Resolve before building any Seurat object; renaming Assay5 layers afterwards
# is error-prone. features.tsv.gz column 2 already holds symbols in this series.
features <- read.table(gzfile(file.path(DATA_DIR, samples$gsm[1], "features.tsv.gz")),
                       header = FALSE, sep = "\t", stringsAsFactors = FALSE)
gene_map <- setNames(features$V2, features$V1)

resolve_names <- function(ids) {
  mapped <- ifelse(ids %in% names(gene_map) & gene_map[ids] != "", gene_map[ids], ids)
  make.unique(mapped)
}


# --- Helpers ---------------------------------------------------------------

# Rough clustering, used only to give DecontX cell labels.
rough_clusters <- function(counts) {
  tmp <- CreateSeuratObject(counts, min.cells = 1, min.features = 100)
  tmp <- NormalizeData(tmp, verbose = FALSE)
  tmp <- FindVariableFeatures(tmp, nfeatures = 1000, verbose = FALSE)
  tmp <- ScaleData(tmp, features = VariableFeatures(tmp), verbose = FALSE)
  tmp <- RunPCA(tmp, npcs = 10, verbose = FALSE)
  tmp <- FindNeighbors(tmp, dims = 1:10, verbose = FALSE)
  tmp <- FindClusters(tmp, resolution = 0.3, verbose = FALSE)

  cl <- setNames(as.character(Idents(tmp)), colnames(tmp))
  cl[setdiff(colnames(counts), names(cl))] <- "0"   # cells tmp dropped
  rm(tmp); gc()
  cl[colnames(counts)]
}

# DecontX: two-component topic model, no empty droplets needed, no tuning.
correct_decontx <- function(counts) {
  z   <- as.integer(factor(rough_clusters(counts)))
  sce <- SingleCellExperiment(list(counts = counts))
  sce <- decontX(sce, z = z, verbose = FALSE)

  corrected <- round(decontXcounts(sce))
  theta     <- setNames(sce$decontX_contamination, colnames(sce))
  message(sprintf("    median theta: %.3f", median(theta)))
  rm(sce); gc()
  list(counts = corrected, metric = theta, metric_name = "decontx_theta")
}


# --- Per-sample: load, QC, correct ------------------------------------------
# One sample in memory at a time (6.3 GB ceiling). QC is computed from the
# uncorrected matrix so that every arm gets exactly the same cells and genes.

seurat_list <- list()
qc_log <- list()

for (i in seq_len(nrow(samples))) {
  sid <- paste0(samples$timepoint[i], "_rep", samples$replicate[i])
  message(sprintf("\n[%d/%d] %s (%s)", i, nrow(samples), samples$gsm[i], sid))

  counts <- Read10X(file.path(DATA_DIR, samples$gsm[i]))
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  rownames(counts) <- resolve_names(rownames(counts))
  n_raw <- ncol(counts)

  # Doublets go BEFORE ambient correction: a doublet's mixed profile would
  # otherwise feed the soup model as if it were contamination.
  dbl    <- colnames(counts) %in% doublets$barcode[doublets$gsm == samples$gsm[i]]
  counts <- counts[, !dbl]
  message(sprintf("    scDblFinder: removed %d doublets", sum(dbl)))

  # Standard QC for sorted live cells: drop empties, dying cells, and the largest
  # droplets (the nFeature cap stays as a second, cruder doublet guard).
  nFeature <- Matrix::colSums(counts > 0)
  mt_rows  <- grep("^mt-", rownames(counts))
  pct_mt   <- 100 * Matrix::colSums(counts[mt_rows, , drop = FALSE]) / Matrix::colSums(counts)
  keep     <- nFeature >= 200 & nFeature <= 5000 & pct_mt < 25

  # Gene filter from the uncorrected matrix, so both arms share a gene set too.
  sub        <- counts[, colnames(counts)[keep], drop = FALSE]
  genes_keep <- rownames(sub)[Matrix::rowSums(sub > 0) >= 3]
  counts     <- sub[genes_keep, , drop = FALSE]
  rm(sub); gc()

  message(sprintf("    QC: %d -> %d cells, %d genes", n_raw, ncol(counts), nrow(counts)))
  qc_log[[sid]] <- c(raw = n_raw, doublets = sum(dbl), passed_qc = ncol(counts))

  res <- switch(CORRECTION,
                none    = list(counts = counts, metric = NULL),
                decontx = correct_decontx(counts))

  # No further filtering here: the cell and gene sets were fixed above.
  obj <- CreateSeuratObject(res$counts, project = sid, min.cells = 0, min.features = 0)
  obj$sample_id  <- sid
  obj$gsm        <- samples$gsm[i]
  obj$condition  <- samples$condition[i]
  obj$timepoint  <- samples$timepoint[i]
  obj$replicate  <- samples$replicate[i]
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
  if (!is.null(res$metric)) obj[[res$metric_name]] <- res$metric[colnames(obj)]

  # DecontX can absorb an entire cell into the soup (theta near 1). Zero-count
  # cells break SCTransform (log_umi = -Inf), so drop them and log how many.
  n_zero <- sum(obj$nCount_RNA == 0)
  if (n_zero > 0) {
    message(sprintf("    dropping %d cell(s) reduced to zero counts by %s", n_zero, CORRECTION))
    obj <- subset(obj, subset = nCount_RNA > 0)
  }
  qc_log[[sid]]["zeroed"] <- n_zero

  seurat_list[[sid]] <- obj
  rm(counts, res, obj); gc()
}

saveRDS(do.call(rbind, qc_log), file.path(OUTPUT_DIR, paste0("qc_log_", CORRECTION, ".rds")))


# --- Merge and integrate ----------------------------------------------------

merged <- merge(seurat_list[[1]], seurat_list[-1],
                add.cell.ids = names(seurat_list), project = "GSE280003_LPS")
merged$condition <- factor(merged$condition, levels = c("Control", "Day3_LPS", "Day6_LPS", "Day15_LPS"))
merged$timepoint <- factor(merged$timepoint, levels = c("D00", "D03", "D06", "D15"))
rm(seurat_list); gc()
message("\nMerged: ", ncol(merged), " cells x ", nrow(merged), " genes")

merged <- SCTransform(merged, vst.flavor = "v2", method = "glmGamPoi",
                      vars.to.regress = "percent.mt", variable.features.n = 2000,
                      ncells = 5000, conserve.memory = TRUE, verbose = TRUE)
gc()

merged <- RunPCA(merged, npcs = 50, verbose = FALSE)
ggsave(file.path(FIGURES_DIR, paste0("elbow_", CORRECTION, ".png")),
       ElbowPlot(merged, ndims = 50) + theme_classic(),
       width = 6, height = 4, dpi = 300, bg = "white")

merged <- RunHarmony(merged, group.by.vars = "sample_id",
                     reduction = "pca", reduction.save = "harmony", verbose = TRUE)
gc()

N_PCS <- 30
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:N_PCS, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:N_PCS, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.8, verbose = FALSE)
message("Clusters: ", length(unique(merged$seurat_clusters)))


# --- Cell type annotation (SingleR + ImmGen, no marker lists) ---------------
# Per cluster rather than per cell: faster, less noisy, and enough for the
# lineage-level question this project asks.

expr    <- GetAssayData(merged, assay = "SCT", layer = "data")
cl_ids  <- sort(unique(as.character(merged$seurat_clusters)))
pseudo  <- sapply(cl_ids, function(cl)
  Matrix::rowMeans(expr[, which(as.character(merged$seurat_clusters) == cl), drop = FALSE]))
rownames(pseudo) <- rownames(expr)
rm(expr); gc()

ref <- celldex::ImmGenData()
sr  <- SingleR(test = pseudo, ref = ref, labels = ref$label.main,
               BPPARAM = BiocParallel::SerialParam())

if (any(sr$delta.next < 0.1)) {
  message("Low-confidence clusters (check manually): ",
          paste(rownames(sr)[sr$delta.next < 0.1], collapse = ", "))
}
rm(ref, pseudo); gc()

merged$cell_type <- unname(setNames(sr$labels, rownames(sr))[as.character(merged$seurat_clusters)])
print(table(merged$cell_type))

saveRDS(merged, file.path(OUTPUT_DIR, OUT_RDS))
message("\nSaved: ", file.path(OUTPUT_DIR, OUT_RDS))
message("Next: 03_extract.R with ARM = \"", CORRECTION, "\"")
