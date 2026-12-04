# =============================================================================
# code_figures / 03: a "Contamination" module score on every cell.
# =============================================================================
#   DS=BLM | LPS | Human  Rscript code_figures/03_contamination_score.R
# Question: where on the UMAP do the contamination genes come from? If the soup
# is made by the disease-associated source, the score should peak in macrophages
# (BLM, IPF) or neutrophils (LPS).
#
# Gene set: every strict contamination call at the main contrast (up before
# correction, n.s. after, in the ambient set; 04_contamination.R), in ANY cell
# type and by ANY correction method, minus housekeeping (mt-, ribosomal, Gm/Rik,
# haemoglobin). Score: Seurat::AddModuleScore on the UNCORRECTED object (SCT
# data layer) - the arm whose cells carry their own transcripts plus the soup,
# i.e. what panel a shows.
# One Seurat object at a time (5.9 GB RAM): the RNA assay is dropped after
# loading, only the score leaves this script.
# Output: <V2_DIR>/data/contam_score_<DS>.rds  (cell, score) + gene list
# =============================================================================

suppressPackageStartupMessages(library(Seurat))

DS   <- Sys.getenv("DS", "BLM")
BASE <- Sys.getenv("BASE_DIR", "F:/solo-project-rna-contamination")
OUT  <- file.path(Sys.getenv("V2_DIR", file.path(BASE, "test-figures-v2")), "data")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SET <- list(
  BLM   = list(dir = "data", obj = "seurat_no_soupx.rds", contrast = "D14", arms = c("decontx", "soupx")),
  LPS   = list(dir = "data_LPS", obj = "seurat_none.rds", contrast = "D06", arms = "decontx"),
  Human = list(dir = "data_GSE136831", obj = "seurat_none.rds", contrast = "IPF", arms = c("decontx", "soupx")))[[DS]]

# --- Gene set ----------------------------------------------------------------
calls <- unique(unlist(lapply(SET$arms, function(a)
  readRDS(file.path(BASE, SET$dir, paste0("contamination_sets_", a, ".rds")))[[SET$contrast]]$gene)))
housekeeping <- grepl("^(mt-|MT-|Rp[sl][0-9]|RP[SL][0-9]|Mrp[sl]|MRP[SL]|Gm[0-9]|Hb[ab]-|HB[AB])|Rik$", calls)
genes <- sort(calls[!housekeeping])
message(sprintf("%s: %d contamination calls, %d after removing housekeeping", DS, length(calls), length(genes)))

# TOP=n keeps only the n calls most abundant in the soup (DecontX ambient profile,
# rank 1 = most-removed gene), so the score follows the soup's dominant genes.
TOP <- as.integer(Sys.getenv("TOP", "0"))
SUFFIX <- if (TOP > 0) paste0("_top", TOP) else ""
if (TOP > 0) {
  amb <- readRDS(file.path(BASE, SET$dir, "ambient_profile_decontx.rds"))
  genes <- head(genes[order(amb$rank[match(genes, amb$gene)])], TOP)
  message(sprintf("  top %d by soup rank: %s", TOP, paste(genes, collapse = ", ")))
}

# --- Score ---------------------------------------------------------------------
obj <- readRDS(file.path(BASE, SET$dir, SET$obj))
DefaultAssay(obj) <- "SCT"
obj[["RNA"]] <- NULL   # not needed for the SCT score; frees ~half the memory
gc()
genes <- intersect(genes, rownames(obj))
message(sprintf("  %d genes present in the SCT assay; %d cells", length(genes), ncol(obj)))

set.seed(2026)
obj <- AddModuleScore(obj, features = list(genes), name = "Contamination", assay = "SCT", seed = 2026)
score <- data.frame(cell = colnames(obj), score = obj$Contamination1, stringsAsFactors = FALSE)

saveRDS(list(score = score, genes = genes), file.path(OUT, paste0("contam_score_", DS, SUFFIX, ".rds")))
message("  saved contam_score_", DS, SUFFIX, ".rds")
