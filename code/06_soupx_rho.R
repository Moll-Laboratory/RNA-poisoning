# =============================================================================
# Script 06: SoupX contamination fraction per sample, floor-free, as a bar plot.
# =============================================================================
# Why this re-estimates instead of reading the saved SoupX object: 6 of the 9
# rho values in seurat_with_soupx.rds sit EXACTLY on the per-timepoint floors
# the old script imposed (D00 0.15 / D07 0.25 / D14 0.35). Plotting those would
# chart the assumption, not the estimate.
#
# Only the per-sample SoupX estimation step is repeated (same logic as
# correct_soupx() in 02_pipeline.R), so this takes minutes, not hours.
# A sample whose estimation fails is reported as NA - never filled in.
#
# NOTE: GEO gives filtered matrices only, so SoupX runs with tod == toc (no
# empty droplets). The figure caption says so.
#
# Writes: data/soupx_rho_floorfree.csv, figures/SuppFig_SoupX_contamination.*
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(dplyr)
  library(ggplot2)
})

set.seed(42)

BASE_DIR <- "E:/solo-project-rna-contamination"
RAW_DIR  <- file.path(BASE_DIR, "data", "raw_counts")
FIG_DIR  <- file.path(BASE_DIR, "figures")

samples <- readRDS(file.path(RAW_DIR, "sample_metadata.rds"))


# --- Floor-free rho for one sample -----------------------------------------

estimate_rho <- function(counts) {
  # Rough clustering: SoupX needs cluster labels to find non-expressing cells.
  tmp <- CreateSeuratObject(counts, min.cells = 1, min.features = 100)
  tmp <- NormalizeData(tmp, verbose = FALSE)
  tmp <- FindVariableFeatures(tmp, nfeatures = 1000, verbose = FALSE)
  tmp <- ScaleData(tmp, features = VariableFeatures(tmp), verbose = FALSE)
  tmp <- RunPCA(tmp, npcs = 10, verbose = FALSE)
  tmp <- FindNeighbors(tmp, dims = 1:10, verbose = FALSE)
  tmp <- FindClusters(tmp, resolution = 0.3, verbose = FALSE)

  cl <- setNames(as.character(Idents(tmp)), colnames(tmp))
  cl[setdiff(colnames(counts), names(cl))] <- "0"
  cl <- cl[colnames(counts)]

  # Cluster-specific markers = genes other clusters should not express.
  markers <- tryCatch(
    FindAllMarkers(tmp, only.pos = TRUE, min.pct = 0.5, logfc.threshold = 1.0,
                   verbose = FALSE),
    error = function(e) NULL)
  rm(tmp); gc()

  nexp <- NULL
  if (!is.null(markers) && nrow(markers) > 0) {
    top  <- markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 4) %>% ungroup()
    nexp <- Filter(function(g) length(g) >= 2, split(top$gene, top$cluster))
  }

  sc <- SoupChannel(tod = counts, toc = counts)
  sc <- setClusters(sc, cl)
  soup <- rowSums(counts)
  sc <- setSoupProfile(sc, data.frame(est = soup / sum(soup), counts = soup,
                                      row.names = rownames(counts)))

  # Try the marker-based estimate first, then autoEstCont. No constants.
  if (!is.null(nexp) && length(nexp) >= 2) {
    r <- tryCatch({
      use <- estimateNonExpressingCells(sc, nonExpressedGeneList = nexp, clusters = cl)
      calculateContaminationFraction(sc, nonExpressedGeneList = nexp, useToEst = use)$metaData$rho[1]
    }, error = function(e) NA_real_)
    if (!is.na(r)) return(list(rho = r, method = "marker genes", note = ""))
  }

  r <- tryCatch(autoEstCont(sc, doPlot = FALSE)$metaData$rho[1],
                error = function(e) structure(NA_real_, msg = conditionMessage(e)))
  if (!is.na(r)) return(list(rho = r, method = "autoEstCont", note = ""))
  list(rho = NA_real_, method = "failed", note = attr(r, "msg"))
}


# --- Run all nine samples ---------------------------------------------------

doublets <- readRDS(file.path(BASE_DIR, "data", "doublets.rds"))
doublets <- doublets[doublets$class == "doublet", ]

res <- do.call(rbind, lapply(seq_len(nrow(samples)), function(i) {
  sid <- paste0(samples$timepoint[i], "_rep", samples$replicate[i])
  message(sprintf("[%d/%d] %s", i, nrow(samples), sid))
  counts <- Read10X(file.path(RAW_DIR, samples$gsm[i]))
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  # Same scDblFinder doublets as 02_pipeline.R, so rho is estimated on the same cells.
  counts <- counts[, !colnames(counts) %in% doublets$barcode[doublets$gsm == samples$gsm[i]]]

  est <- estimate_rho(counts)
  message(sprintf("    rho = %s (%s)", ifelse(is.na(est$rho), "NA", sprintf("%.3f", est$rho)), est$method))
  data.frame(sample_id = sid, timepoint = samples$timepoint[i],
             rho = est$rho, method = est$method, note = est$note,
             stringsAsFactors = FALSE)
}))

# Side-by-side with the saved (floored) values, for the record.
saved <- unique(readRDS(file.path(BASE_DIR, "data", "cache", "cells_soupx.rds"))[, c("sample_id", "soupx_rho")])
res$rho_saved_with_floors <- saved$soupx_rho[match(res$sample_id, saved$sample_id)]
write.csv(res, file.path(BASE_DIR, "data", "soupx_rho_floorfree.csv"), row.names = FALSE)
print(res[, c("sample_id", "rho", "method", "rho_saved_with_floors")], row.names = FALSE)


# --- Bar plot: mean +/- SD, replicate dots ---------------------------------

res$pct <- 100 * res$rho
summ <- res %>% filter(!is.na(pct)) %>% group_by(timepoint) %>%
  summarise(mean = mean(pct), sd = sd(pct), n = n(), .groups = "drop")

p <- ggplot(summ, aes(timepoint, mean)) +
  geom_col(fill = "grey80", colour = "grey30", width = 0.6, linewidth = 0.3) +
  geom_errorbar(aes(ymin = pmax(mean - sd, 0), ymax = mean + sd), width = 0.2, linewidth = 0.4) +
  geom_jitter(data = res[!is.na(res$pct), ], aes(timepoint, pct),
              width = 0.08, height = 0, size = 2.2, colour = "#C0392B") +
  geom_text(aes(label = paste0("n = ", n), y = 0), vjust = -0.6, size = 3, colour = "grey30") +
  scale_x_discrete(labels = c(D00 = "Day 0\n(Control)", D07 = "Day 7\nBleomycin", D14 = "Day 14\nBleomycin")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "SoupX-inferred contamination",
       subtitle = "Bars: mean; error bars: SD; dots: biological replicates",
       caption = "Floor-free estimate, GSE280003. SoupX run on filtered\nmatrices only (tod = toc, no empty droplets).",
       x = NULL, y = "Contamination fraction (rho, %)") +
  theme_classic(base_size = 11) +
  theme(plot.caption = element_text(size = 7, colour = "grey40"))

for (ext in c("pdf", "png")) {
  ggsave(file.path(FIG_DIR, paste0("SuppFig_SoupX_contamination.", ext)), p,
         width = 4.5, height = 5, dpi = 300, bg = "white")
}
message("\nSaved SuppFig_SoupX_contamination (PDF + PNG)")
