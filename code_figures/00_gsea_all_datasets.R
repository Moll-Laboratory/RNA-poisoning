# =============================================================================
# code_figures / 00: GO BP GSEA for every dataset, arm and figure cell type.
# =============================================================================
# Same settings as code/07_gsea.R (gseGO, BP, set size 15-500, BH, eps = 0,
# seed 2026, ranked by log2FC of every tested gene, pvalueCutoff = 1). The BLM
# uncorrected / DecontX runs for T, B and NK cells come from data/gsea_D14.rds as
# they are; any (arm, cell type) already in test-figures-v2/data/gsea_<DS>.rds is
# kept, so only missing runs are computed.
#   BLM    D14 vs Control   Uncorrected, DecontX, SoupX
#   LPS    D06 vs Control   Uncorrected, DecontX (no SoupX arm for LPS)
#   Human  IPF vs Control   Uncorrected, DecontX, SoupX
# Cell types: lymphocytes plus the structural lineages (count panels); every
# lineage in human, to search it for terms lost after correction.
# Output: test-figures-v2/data/gsea_<BLM|LPS|Human>.rds = list(arm = list(cell type = gseaResult))
# Caches only, no Seurat object. ~1.5 min per run.
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(org.Hs.eg.db)
})

BASE <- Sys.getenv("BASE_DIR", "F:/solo-project-rna-contamination")
OUT  <- file.path(Sys.getenv("V2_DIR", file.path(BASE, "test-figures-v2")), "data")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

RUNS <- list(
  BLM   = list(dir = "data",           contrast = "D14", org = org.Mm.eg.db,
               arms = c(none = "none", decontx = "decontx", soupx = "soupx"),
               cell_types = c("T cells", "B cells", "NK cells", "Endothelial cells", "Fibroblasts")),
  LPS   = list(dir = "data_LPS",       contrast = "D06", org = org.Mm.eg.db,
               arms = c(none = "none", decontx = "decontx"),
               cell_types = c("T cells", "B cells", "NK cells", "NKT", "Endothelial cells", "Fibroblasts")),
  Human = list(dir = "data_GSE136831", contrast = "IPF", org = org.Hs.eg.db,
               arms = c(none = "none", decontx = "decontx", soupx = "soupx"),
               cell_types = c("T cells", "B cells", "NK cells", "Endothelial", "Stromal", "Epithelial",
                              "ILC", "pDC", "DC", "Monocytes", "Macrophages", "Alveolar macrophages")))

ranked_list <- function(d, ct, contrast) {
  col <- if ("contrast" %in% names(d)) "contrast" else "timepoint"
  d <- d[d$cell_type == ct & d[[col]] == contrast, ]
  v <- setNames(d$avg_log2FC, d$gene)
  sort(v[!duplicated(names(v))], decreasing = TRUE)
}

for (ds in if (nzchar(Sys.getenv("DS"))) Sys.getenv("DS") else names(RUNS)) {   # DS=<name>: one dataset
  r   <- RUNS[[ds]]
  out <- file.path(OUT, paste0("gsea_", ds, ".rds"))
  res <- if (file.exists(out)) readRDS(out) else
    if (ds == "BLM") readRDS(file.path(BASE, "data", "gsea_D14.rds"))$gsea else list()
  for (arm in names(r$arms)) {
    todo <- setdiff(r$cell_types, names(res[[arm]]))
    if (!length(todo)) next
    degs <- readRDS(file.path(BASE, r$dir, "cache", paste0("degs_", r$arms[[arm]], ".rds")))
    for (ct in todo) {
      rk <- ranked_list(degs, ct, r$contrast)
      set.seed(2026)
      g <- gseGO(geneList = rk, OrgDb = r$org, keyType = "SYMBOL", ont = "BP",
                 minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, pAdjustMethod = "BH",
                 eps = 0, seed = TRUE, verbose = FALSE)
      res[[arm]][[ct]] <- g
      message(sprintf("%-5s %-8s %-17s %5d genes  %4d terms, %4d up / %4d down (padj < 0.05)",
                      ds, arm, ct, length(rk), nrow(g@result),
                      sum(g@result$p.adjust < 0.05 & g@result$NES > 0),
                      sum(g@result$p.adjust < 0.05 & g@result$NES < 0)))
      saveRDS(res, out)   # after every run, so an interruption loses one run at most
    }
  }
  message("saved gsea_", ds, ".rds")
}
