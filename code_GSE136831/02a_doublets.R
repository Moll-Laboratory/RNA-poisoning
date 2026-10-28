# =============================================================================
# Script 02a (GSE136831): Doublet calls with scDblFinder, once per 10x library.
# =============================================================================
# The authors already flagged a "Multiplet" category, which 02_pipeline.R drops.
# This adds an independent, standard call on top, so that the doublet removal
# is the same method in all three datasets.
#
# Run on ALL the authors' called cells of a library - their Multiplets included -
# so scDblFinder sees a realistic doublet rate; both kinds are then dropped. The
# agreement between the two calls is printed as a sanity check.
# Called on uncorrected counts and saved, so every arm drops the same cells.
#
# Output: data_GSE136831/doublets.rds - library, barcode, class, score, authors_multiplet
# =============================================================================

suppressPackageStartupMessages({
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
  library(Matrix)
})

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data_GSE136831")
RAW_DIR  <- file.path(DATA_DIR, "raw")

design    <- readRDS(file.path(DATA_DIR, "sample_metadata.rds"))
cell_meta <- readRDS(file.path(DATA_DIR, "cell_metadata.rds"))
libs      <- design$libraries

# zUMIs files are gzip-wrapped RDS: strip one gzip layer first (see 02_pipeline.R).
read_library <- function(file) {
  tmp <- tempfile(fileext = ".rds")
  R.utils::gunzip(file.path(RAW_DIR, file), destname = tmp, remove = FALSE, overwrite = TRUE)
  x <- readRDS(tmp); unlink(tmp)
  m <- x$umicount$inex$all          # the matrix that reproduces the atlas
  rm(x); gc()
  m
}

calls <- list()
for (i in seq_len(nrow(libs))) {
  lib <- libs$library[i]
  all_m <- read_library(libs$file[i])

  cm <- cell_meta[cell_meta$Library_Identity == lib, ]
  cm$barcode <- sub("^.*_", "", cm$CellBarcode_Identity)
  cm <- cm[cm$barcode %in% colnames(all_m), ]

  set.seed(42)
  sce <- scDblFinder(SingleCellExperiment(list(counts = all_m[, cm$barcode])),
                     BPPARAM = SerialParam(), verbose = FALSE)

  d <- data.frame(library = lib, barcode = colnames(sce),
                  class = as.character(sce$scDblFinder.class),
                  score = sce$scDblFinder.score,
                  authors_multiplet = cm$CellType_Category == "Multiplet",
                  stringsAsFactors = FALSE)
  calls[[lib]] <- d
  message(sprintf("%-7s %5d cells | scDblFinder %4d doublets (%.1f%%) | authors' multiplets %3d, of which scDblFinder also called %3d",
                  lib, nrow(d), sum(d$class == "doublet"), 100 * mean(d$class == "doublet"),
                  sum(d$authors_multiplet), sum(d$authors_multiplet & d$class == "doublet")))
  rm(all_m, sce); gc()
}

calls <- do.call(rbind, calls)
rownames(calls) <- NULL
saveRDS(calls, file.path(DATA_DIR, "doublets.rds"))
message(sprintf("\nTotal: %d scDblFinder doublets of %d cells (%.1f%%); %d new beyond the authors' multiplets",
                sum(calls$class == "doublet"), nrow(calls), 100 * mean(calls$class == "doublet"),
                sum(calls$class == "doublet" & !calls$authors_multiplet)))
