# =============================================================================
# Script 02 (GSE136831): One pipeline, three correction arms. Human IPF lung.
# =============================================================================
#   "none"    baseline                    -> seurat_none.rds
#   "decontx" DecontX (primary)           -> seurat_decontx.rds
#   "soupx"   SoupX (orthogonal)          -> seurat_soupx.rds
#
# Correction mode MATCHES the mouse pipeline: DecontX without background droplets,
# SoupX with tod == toc. Empty droplets were tested and rejected, because in this
# subset they are confounded with disease:
#   * zUMIs keeps only the top 10,000 barcodes per library, and the large IPF
#     libraries exhaust that cap. True empties (< 300 UMI): thousands per control
#     library, but 5 (145I-a), 33 (040I-b) and 661 (158I-b) in IPF.
#   * The only non-cell barcodes left in those libraries are 300-1,000-UMI debris,
#     whose profile correlates with CELLS (Spearman 0.84-0.94), not with true
#     empties (0.58-0.70). Using it as background would strip real cellular
#     expression - and only in IPF.
#
# Differences from the mouse pipeline:
#   * Correction runs per 10x LIBRARY (one channel = one soup).
#   * QC is applied ONCE, on uncorrected counts, BEFORE correction, so all three
#     arms contain exactly the same cells. (In mouse, independent QC per arm left
#     only 96-98% shared barcodes, which is why mouse needed 03b's barcode fix.)
#   * Cell types are the AUTHORS' published labels (Adams et al. 2020), collapsed
#     to lineages - a deliberate exception to the SingleR rule: they are
#     lung-specific, and identical across arms, so before/after groups match.
#   * inex (intron + exon) counts: this is the matrix that reproduces the
#     published atlas exactly (166/166 cells matched on nUMI).
# =============================================================================

CORRECTION <- "decontx"   # "none" | "decontx" | "soupx"
if (nzchar(Sys.getenv("CORRECTION"))) CORRECTION <- Sys.getenv("CORRECTION")

suppressPackageStartupMessages({
  library(Seurat)          # explicit: lazy S4 auto-load breaks RcppAnnoy
  library(harmony)
  library(celda)
  library(SoupX)
  library(SingleCellExperiment)
  library(Matrix)
  library(ggplot2)
})

set.seed(42)

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data_GSE136831")
RAW_DIR  <- file.path(DATA_DIR, "raw")
FIG_DIR  <- file.path(BASE_DIR, "figures_GSE136831")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_RDS <- file.path(DATA_DIR, paste0("seurat_", CORRECTION, ".rds"))
stopifnot(CORRECTION %in% c("none", "decontx", "soupx"))

design    <- readRDS(file.path(DATA_DIR, "sample_metadata.rds"))
cell_meta <- readRDS(file.path(DATA_DIR, "cell_metadata.rds"))
libs      <- design$libraries

# scDblFinder calls from 02a_doublets.R (run once, on uncorrected counts).
doublets <- readRDS(file.path(DATA_DIR, "doublets.rds"))
doublets <- doublets[doublets$class == "doublet", ]

genes <- read.delim(gzfile(file.path(DATA_DIR, "gene_ids.txt.gz")), stringsAsFactors = FALSE)
symbol_of <- setNames(genes$HGNC_EnsemblAlt_GeneID, genes$Ensembl_GeneID)

# Authors' identities collapsed to lineages. A lookup of published labels, not a
# marker list. Alveolar and interstitial/monocyte-derived macrophages are kept
# apart: the SPP1-high pro-fibrotic population sits in the latter.
LINEAGE <- c(
  B = "B cells", B_Plasma = "Plasma cells",
  T = "T cells", T_Cytotoxic = "T cells", T_Regulatory = "T cells",
  NK = "NK cells", ILC_A = "ILC", ILC_B = "ILC",
  Macrophage = "Macrophages", Macrophage_Alveolar = "Alveolar macrophages",
  cMonocyte = "Monocytes", ncMonocyte = "Monocytes",
  cDC1 = "DC", cDC2 = "DC", DC_Mature = "DC", DC_Langerhans = "DC",
  pDC = "pDC", Mast = "Mast cells",
  Fibroblast = "Stromal", Myofibroblast = "Stromal", SMC = "Stromal", Pericyte = "Stromal")
category_lineage <- c(Epithelial = "Epithelial", Endothelial = "Endothelial")

message("=== GSE136831 pipeline: correction = ", CORRECTION, " ===")


# --- Per-library helpers ----------------------------------------------------

# zUMIs files are gzip-wrapped RDS: strip one gzip layer to a temp file first.
read_library <- function(file) {
  tmp <- tempfile(fileext = ".rds")
  R.utils::gunzip(file.path(RAW_DIR, file), destname = tmp, remove = FALSE, overwrite = TRUE)
  x <- readRDS(tmp)
  unlink(tmp)
  m <- x$umicount$inex$all
  rm(x); gc()
  sym <- ifelse(rownames(m) %in% names(symbol_of), symbol_of[rownames(m)], rownames(m))
  rownames(m) <- make.unique(sym)
  m
}

# DecontX, default mode (no background): the same mode as the mouse arm.
# z = the authors' identities.
correct_decontx <- function(cells_m, labels) {
  sce <- SingleCellExperiment(list(counts = cells_m))
  sce <- decontX(sce, z = labels, verbose = FALSE)
  list(counts = round(decontXcounts(sce)),
       metric = setNames(sce$decontX_contamination, colnames(sce)),
       metric_name = "decontx_theta")
}

# SoupX, tod == toc as in mouse: soup profile approximated from aggregate counts,
# rho estimated automatically from the authors' cell groups. No floors.
correct_soupx <- function(cells_m, labels) {
  sc   <- SoupChannel(tod = cells_m, toc = cells_m, calcSoupProfile = FALSE)
  soup <- Matrix::rowSums(cells_m)
  sc   <- setSoupProfile(sc, data.frame(est = soup / sum(soup), counts = soup,
                                        row.names = rownames(cells_m)))
  sc <- setClusters(sc, setNames(labels, colnames(cells_m)))
  sc <- autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE)
  rho <- sc$metaData$rho[1]
  message(sprintf("    SoupX rho: %.3f", rho))
  list(counts = adjustCounts(sc, roundToInt = TRUE),
       metric = setNames(rep(rho, ncol(cells_m)), colnames(cells_m)),
       metric_name = "soupx_rho")
}


# --- Per library: define cells, QC, correct ---------------------------------

obj_list <- list()
qc_log   <- list()

for (i in seq_len(nrow(libs))) {
  lib <- libs$library[i]
  message(sprintf("\n[%d/%d] %s (%s, %s)", i, nrow(libs), lib, libs$subject[i], libs$disease[i]))

  all_m <- read_library(libs$file[i])
  umi   <- Matrix::colSums(all_m)

  # Cells = the authors' calls for this library, minus their flagged multiplets
  # and minus the scDblFinder doublets from 02a_doublets.R (same cells in every arm).
  cm <- cell_meta[cell_meta$Library_Identity == lib & cell_meta$CellType_Category != "Multiplet", ]
  cm$barcode <- sub("^.*_", "", cm$CellBarcode_Identity)
  cm <- cm[cm$barcode %in% colnames(all_m), ]
  dbl <- cm$barcode %in% doublets$barcode[doublets$library == lib]
  cm  <- cm[!dbl, ]
  message(sprintf("    scDblFinder: removed %d doublets", sum(dbl)))

  # Standard human QC, once, on UNcorrected counts -> identical cells in every arm.
  cells_m <- all_m[, cm$barcode, drop = FALSE]
  n_feat  <- Matrix::colSums(cells_m > 0)
  mito    <- grepl("^MT-", rownames(cells_m))
  pct_mt  <- 100 * Matrix::colSums(cells_m[mito, , drop = FALSE]) / Matrix::colSums(cells_m)
  keep    <- n_feat >= 200 & n_feat <= 6000 & pct_mt < 20
  cm      <- cm[keep, ]
  cells_m <- cells_m[, keep, drop = FALSE]

  # Logged for disclosure only: how many true empties each library actually has.
  called   <- sub("^.*_", "", cell_meta$CellBarcode_Identity[cell_meta$Library_Identity == lib])
  non_cell <- umi[setdiff(names(umi), called)]
  message(sprintf("    cells %d -> %d after QC | non-cell barcodes < 300 UMI: %d",
                  length(keep), sum(keep), sum(non_cell < 300)))
  qc_log[[lib]] <- data.frame(library = lib, doublets = sum(dbl),
                              cells_in = length(keep), cells_kept = sum(keep),
                              barcodes = length(umi), empties_lt300 = sum(non_cell < 300))

  labels <- cm$Manuscript_Identity
  res <- switch(CORRECTION,
    none    = list(counts = cells_m, metric = NULL),
    decontx = correct_decontx(cells_m, labels),
    soupx   = correct_soupx(cells_m, labels))

  # Prefix barcodes with the library so they are unique after merging.
  counts <- res$counts
  colnames(counts) <- paste0(lib, "_", colnames(counts))

  # DecontX can attribute a cell's ENTIRE profile to contamination (theta ~ 1),
  # which after rounding leaves zero counts and breaks SCTransform (log 0).
  # Drop and log them. In this draw: 20 cells, all macrophages - the source
  # lineage whose own profile looks like the soup.
  zero <- Matrix::colSums(counts) == 0
  if (any(zero)) {
    message(sprintf("    dropped %d cells with zero counts after correction (%s)", sum(zero),
                    paste(names(table(cm$Manuscript_Identity[match(sub(paste0("^", lib, "_"), "", colnames(counts)[zero]), cm$barcode)])), collapse = ", ")))
    counts <- counts[, !zero, drop = FALSE]
  }
  qc_log[[lib]]$zero_after_correction <- sum(zero)

  obj <- CreateSeuratObject(counts, project = lib, min.cells = 0, min.features = 0)

  # Attach metadata by barcode, never by position.
  bc <- substring(colnames(obj), nchar(lib) + 2)
  rownames(cm) <- cm$barcode
  obj$library   <- lib
  obj$subject   <- libs$subject[i]
  obj$condition <- libs$disease[i]
  obj$category  <- cm[bc, "CellType_Category"]
  obj$identity  <- cm[bc, "Manuscript_Identity"]
  obj$cell_type <- unname(ifelse(obj$identity %in% names(LINEAGE),
                                 LINEAGE[obj$identity], category_lineage[obj$category]))
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  if (!is.null(res$metric)) obj[[res$metric_name]] <- unname(res$metric[bc])

  obj_list[[lib]] <- obj
  rm(all_m, cells_m, counts, res, obj); gc()
}

saveRDS(do.call(rbind, qc_log), file.path(DATA_DIR, paste0("qc_log_", CORRECTION, ".rds")))


# --- Merge, optional immune filter, integrate ------------------------------

merged <- merge(obj_list[[1]], obj_list[-1], project = "GSE136831")
rm(obj_list); gc()
merged$condition <- factor(merged$condition, levels = c("Control", "IPF"))

# Only if the draw exceeded 50k cells - applied AFTER correction, so epithelial
# and stromal cells still informed each library's soup model.
if (isTRUE(design$immune_only)) {
  merged <- subset(merged, subset = category %in% c("Myeloid", "Lymphoid"))
  message("Immune-only filter applied")
}

message("Merged: ", ncol(merged), " cells x ", nrow(merged), " genes")

merged <- SCTransform(merged, vst.flavor = "v2", method = "glmGamPoi",
                      vars.to.regress = "percent.mt", variable.features.n = 2000,
                      ncells = 5000, conserve.memory = TRUE, verbose = FALSE)
gc()

merged <- RunPCA(merged, npcs = 50, verbose = FALSE)
merged <- RunHarmony(merged, group.by.vars = "library",
                     reduction = "pca", reduction.save = "harmony", verbose = FALSE)
merged <- RunUMAP(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:30, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.8, verbose = FALSE)

print(table(merged$cell_type, merged$condition))

saveRDS(merged, OUT_RDS)
message("\nSaved: ", OUT_RDS)
