# =============================================================================
# Script 02a: Doublet calls with scDblFinder, once per sample, shared by all arms.
# =============================================================================
# Before this step the only doublet filter was the nFeature <= 5000 cap, which
# catches large doublets but misses heterotypic ones of ordinary size (e.g. a
# B cell + macrophage droplet, which also looks exactly like "contamination").
#
# Doublets are called ONCE, on the uncorrected counts, and saved to a file.
# 02_pipeline.R then drops the same barcodes in every correction arm, so the
# arms differ only in the ambient correction, never in which cells were called
# doublets. (scDblFinder is stochastic; running it inside each arm would give
# three slightly different doublet sets.)
#
# Input : data_LPS/raw_counts/<GSM>/ (the GEO filtered matrices)
# Output: data_LPS/doublets.rds - one row per barcode: gsm, barcode, class, score
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)               # explicit: lazy S4 auto-load breaks RcppAnnoy
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
  library(Matrix)
})

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data_LPS", "raw_counts")
OUT_RDS  <- file.path(BASE_DIR, "data_LPS", "doublets.rds")

samples <- readRDS(file.path(DATA_DIR, "sample_metadata.rds"))

calls <- list()
for (i in seq_len(nrow(samples))) {
  gsm <- samples$gsm[i]
  counts <- Read10X(file.path(DATA_DIR, gsm))
  if (is.list(counts)) counts <- counts[["Gene Expression"]]

  # Drop empties and dying cells first (the same thresholds as 02), but NOT the
  # nFeature upper cap: the high-gene droplets are exactly what scDblFinder
  # should see, and they help it model what a doublet looks like.
  n_feat <- Matrix::colSums(counts > 0)
  mt     <- grepl("^mt-", rownames(counts))
  pct_mt <- 100 * Matrix::colSums(counts[mt, , drop = FALSE]) / pmax(1, Matrix::colSums(counts))
  counts <- counts[, n_feat >= 200 & pct_mt < 25]

  # Fixed seed per sample: same input -> same calls (the bleomycin folder shares the
  # three control libraries and gets identical calls for them).
  set.seed(42)
  sce <- scDblFinder(SingleCellExperiment(list(counts = counts)),
                     BPPARAM = SerialParam(), verbose = FALSE)

  calls[[gsm]] <- data.frame(gsm = gsm, barcode = colnames(sce),
                             class = as.character(sce$scDblFinder.class),
                             score = sce$scDblFinder.score,
                             nFeature = n_feat[colnames(sce)],
                             stringsAsFactors = FALSE)
  d <- calls[[gsm]]
  message(sprintf("%s: %d cells, %d doublets (%.1f%%) | of those, %d above the old 5,000-gene cap",
                  gsm, nrow(d), sum(d$class == "doublet"), 100 * mean(d$class == "doublet"),
                  sum(d$class == "doublet" & d$nFeature > 5000)))
  rm(counts, sce); gc()
}

calls <- do.call(rbind, calls)
rownames(calls) <- NULL
saveRDS(calls, OUT_RDS)
message(sprintf("\nTotal: %d doublets of %d cells (%.1f%%). Saved %s",
                sum(calls$class == "doublet"), nrow(calls),
                100 * mean(calls$class == "doublet"), OUT_RDS))
