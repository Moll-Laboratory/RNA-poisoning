# =============================================================================
# Script 02: One pipeline, three correction arms.
# =============================================================================
# QC -> ambient correction -> SCTransform v2 -> Harmony -> UMAP -> SingleR.
# Set CORRECTION below and run once per arm; each arm writes its own RDS.
#
#   "none"    baseline, no ambient correction        -> seurat_no_soupx.rds
#   "decontx" DecontX (primary)                      -> seurat_with_decontx.rds
#   "soupx"   SoupX (orthogonal validation)          -> seurat_with_soupx.rds
#
# NOTE on SoupX: GEO gives no empty droplets, so SoupX runs with tod == toc and
# estimates the soup from within-cluster variation. Whatever rho autoEstCont
# returns is used as-is. Do NOT add per-timepoint rho floors: the old script did
# that (D00 0.15 / D07 0.25 / D14 0.35) and it hard-codes this study's own
# conclusion into its input.
# =============================================================================

CORRECTION <- "decontx"   # "none" | "decontx" | "soupx"
if (nzchar(Sys.getenv("CORRECTION"))) CORRECTION <- Sys.getenv("CORRECTION")   # batch override

suppressPackageStartupMessages({
  library(Seurat)          # must be explicit: lazy S4 auto-load breaks RcppAnnoy
  library(harmony)
  library(celda)           # decontX
  library(SingleR)
  library(celldex)
  library(BiocParallel)
  library(SingleCellExperiment)
  library(dplyr)
  library(ggplot2)
  library(Matrix)
})

set.seed(42)

BASE_DIR    <- "E:/solo-project-rna-contamination"
DATA_DIR    <- file.path(BASE_DIR, "data", "raw_counts")
OUTPUT_DIR  <- file.path(BASE_DIR, "data")
FIGURES_DIR <- file.path(BASE_DIR, "figures")
dir.create(FIGURES_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_RDS <- c(none    = "seurat_no_soupx.rds",
             decontx = "seurat_with_decontx.rds",
             soupx   = "seurat_with_soupx.rds")[CORRECTION]
stopifnot(!is.na(OUT_RDS))

samples <- readRDS(file.path(DATA_DIR, "sample_metadata.rds"))
message("=== Pipeline: correction = ", CORRECTION, " ===")

# scDblFinder calls from 02a_doublets.R: the same barcodes are dropped in every arm.
doublets <- readRDS(file.path(OUTPUT_DIR, "doublets.rds"))
doublets <- doublets[doublets$class == "doublet", ]


# --- Gene symbols ----------------------------------------------------------
# Resolve Ensembl IDs to symbols BEFORE building any Seurat object; renaming
# Assay5 layers afterwards is error-prone. features.tsv.gz column 2 usually
# already holds symbols, so biomaRt is only a fallback.
features <- read.table(gzfile(file.path(DATA_DIR, samples$gsm[1], "features.tsv.gz")),
                       header = FALSE, sep = "\t", stringsAsFactors = FALSE)

if (mean(grepl("^ENSMUSG", features$V2)) < 0.5) {
  gene_map <- setNames(features$V2, features$V1)
} else {
  library(biomaRt)
  mart <- useDataset("mmusculus_gene_ensembl",
                     useMart("ensembl", host = "https://www.ensembl.org"))
  bm <- getBM(c("ensembl_gene_id", "external_gene_name"),
              filters = "ensembl_gene_id", values = features$V1, mart = mart)
  gene_map <- setNames(bm$external_gene_name, bm$ensembl_gene_id)
}

resolve_names <- function(ids) {
  mapped <- ifelse(ids %in% names(gene_map) & gene_map[ids] != "", gene_map[ids], ids)
  make.unique(mapped)
}


# --- Helpers ---------------------------------------------------------------

# Rough clustering used only to give the correction methods cell labels.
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
  list(clusters = cl[colnames(counts)], obj = tmp)
}

# DecontX: two-component topic model, no empty droplets needed, no tuning.
correct_decontx <- function(counts) {
  rc <- rough_clusters(counts)
  rc$obj <- NULL; gc()          # DecontX needs only the labels, free the object
  sce <- SingleCellExperiment(list(counts = counts))
  sce <- decontX(sce, z = as.integer(factor(rc$clusters)), verbose = FALSE)

  corrected <- round(decontXcounts(sce))
  theta     <- setNames(sce$decontX_contamination, colnames(sce))
  message(sprintf("    median theta: %.3f", median(theta)))
  rm(sce); gc()
  list(counts = corrected, metric = theta, metric_name = "decontx_theta")
}

# SoupX: soup profile approximated from aggregate counts (tod == toc), rho
# estimated from cluster-specific genes. No floors, no fallback constants.
correct_soupx <- function(counts) {
  library(SoupX)
  rc  <- rough_clusters(counts)
  tmp <- rc$obj

  # Cluster-specific markers are exactly the genes other clusters should NOT
  # express, so any signal there is ambient. Fully data-driven.
  markers <- tryCatch(
    FindAllMarkers(tmp, only.pos = TRUE, min.pct = 0.5,
                   logfc.threshold = 1.0, verbose = FALSE),
    error = function(e) NULL)
  rm(tmp); gc()

  nexp <- NULL
  if (!is.null(markers) && nrow(markers) > 0) {
    top <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 4) %>% ungroup()
    nexp <- Filter(function(g) length(g) >= 2, split(top$gene, top$cluster))
  }

  sc <- SoupChannel(tod = counts, toc = counts)
  sc <- setClusters(sc, rc$clusters)
  soup <- rowSums(counts)
  sc <- setSoupProfile(sc, data.frame(est = soup / sum(soup), counts = soup,
                                      row.names = rownames(counts)))

  if (!is.null(nexp) && length(nexp) >= 2) {
    sc <- calculateContaminationFraction(
      sc, nonExpressedGeneList = nexp,
      useToEst = estimateNonExpressingCells(sc, nonExpressedGeneList = nexp,
                                            clusters = rc$clusters))
  } else {
    sc <- autoEstCont(sc, doPlot = FALSE)   # fallback, still data-driven
  }

  rho <- sc$metaData$rho[1]
  message(sprintf("    rho: %.3f", rho))
  list(counts = adjustCounts(sc, roundToInt = TRUE),
       metric = setNames(rep(rho, ncol(counts)), colnames(counts)),
       metric_name = "soupx_rho")
}


# --- Per-sample: load, correct, QC -----------------------------------------
# One sample in memory at a time (6.3 GB ceiling).

seurat_list <- list()

for (i in seq_len(nrow(samples))) {
  sid <- paste0(samples$timepoint[i], "_rep", samples$replicate[i])
  message(sprintf("\n[%d/%d] %s (%s)", i, nrow(samples), samples$gsm[i], sid))

  counts <- Read10X(file.path(DATA_DIR, samples$gsm[i]))
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  rownames(counts) <- resolve_names(rownames(counts))

  # Doublets go BEFORE ambient correction: a doublet's mixed profile would
  # otherwise feed the soup model as if it were contamination.
  dbl <- colnames(counts) %in% doublets$barcode[doublets$gsm == samples$gsm[i]]
  counts <- counts[, !dbl]
  message(sprintf("    scDblFinder: removed %d doublets", sum(dbl)))

  res <- switch(CORRECTION,
                none    = list(counts = counts, metric = NULL),
                decontx = correct_decontx(counts),
                soupx   = correct_soupx(counts))

  obj <- CreateSeuratObject(res$counts, project = sid,
                            min.cells = 3, min.features = 200)
  obj$sample_id <- sid
  obj$gsm       <- samples$gsm[i]
  obj$condition <- samples$condition[i]
  obj$timepoint <- samples$timepoint[i]
  obj$replicate <- samples$replicate[i]
  if (!is.null(res$metric)) obj[[res$metric_name]] <- res$metric[colnames(obj)]

  # Standard QC for sorted live cells: drop empties, dying cells, and the
  # largest droplets (the nFeature cap stays as a second, cruder doublet guard).
  # mt < 25% is the usual mouse threshold.
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
  n_before <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 5000 & percent.mt < 25)
  message(sprintf("    QC: %d -> %d cells", n_before, ncol(obj)))

  seurat_list[[sid]] <- obj
  rm(counts, res, obj); gc()
}


# --- Merge and integrate ----------------------------------------------------

merged <- merge(seurat_list[[1]], seurat_list[-1],
                add.cell.ids = names(seurat_list), project = "GSE280003")
merged$condition <- factor(merged$condition, levels = c("Control", "Day7_BLM", "Day14_BLM"))
merged$timepoint <- factor(merged$timepoint, levels = c("D00", "D07", "D14"))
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
# Annotated per cluster rather than per cell: faster, less noisy, and enough
# for the lineage-level question this project asks.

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
