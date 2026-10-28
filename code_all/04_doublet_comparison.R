# =============================================================================
# code_all/04: Do the findings survive scDblFinder doublet removal? (Task 1)
# =============================================================================
# Compares the pre-doublet snapshot (_pre_doublets/) with the current results,
# dataset by dataset, on the claims each figure makes:
#   * cells after QC, and how much the correction removed
#   * the ambient rank of the genes the story rests on
#   * the false-DEG test for those genes in B / T / NK: up before correction,
#     n.s. after (the strict contamination call)
#   * the number of contamination calls, and the top PanglaoDB / WikiPathways terms
# Reads caches only. Writes data_all/doublet_comparison.xlsx.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")
suppressPackageStartupMessages(library(writexl))

ROOTS <- c(before_doublets = file.path(BASE_DIR, "_pre_doublets"), after_doublets = BASE_DIR)
dir_of <- function(root, ds) file.path(root, basename(DATASETS[[ds]]$data_dir))
rd <- function(root, ds, ...) readRDS(file.path(dir_of(root, ds), ...))

# The genes each dataset's figures are about.
STORY <- list(BLM   = c("Spp1", "Fabp5", "Gpnmb", "Ccl6", "Apoe", "C1qa", "Lyz2", "Cd74"),
              LPS   = c("S100a8", "S100a9", "Spp1", "Gpnmb"),
              Human = c("CCL18", "SPP1", "GPNMB", "CD74", "C1QB"))

overview <- list(); genes <- list(); terms <- list()

for (ds in names(DATASETS)) {
  cfg <- DATASETS[[ds]]
  for (state in names(ROOTS)) {
    root <- ROOTS[[state]]
    cells_n <- nrow(rd(root, ds, "cache", "cells_decontx.rds"))
    amb     <- rd(root, ds, "ambient_profile_decontx.rds")
    sets    <- rd(root, ds, "contamination_sets_decontx.rds")
    calls   <- switch(ds, BLM = rbind(sets$D07, sets$D14), LPS = sets$strict,
                      Human = transform(sets$IPF, timepoint = "IPF"))
    pw      <- rd(root, ds, "pathways_decontx.rds")$results

    top_term <- function(lib) { d <- pw[pw$library == lib, ]; d <- d[order(d$p), ]
      paste(sprintf("%s (%.1e)", short_term(head(d$term, 3)), head(d$padj, 3)), collapse = "; ") }
    overview[[paste(ds, state)]] <- data.frame(
      dataset = ds, state = state, cells_decontx_arm = cells_n,
      ambient_set_genes = length(sets$ambient_set),
      contamination_calls = nrow(calls), contamination_genes = length(unique(calls$gene)),
      top_cell_types = top_term("Cell type"), top_pathways = top_term("Pathway"),
      stringsAsFactors = FALSE)

    # The false-DEG test for each story gene in each lymphoid lineage x contrast.
    degs_at <- function(arm) {
      d <- rd(root, ds, "cache", paste0("degs_", arm, ".rds"))
      if (!"contrast" %in% names(d)) d$contrast <- d$timepoint
      d
    }
    dn <- degs_at("none"); dd <- degs_at("decontx")
    for (g in STORY[[ds]]) for (ct in LYMPHOID) for (cn in cfg$contrasts) {
      b <- dn[dn$gene == g & dn$cell_type == ct & dn$contrast == cn, ]
      a <- dd[dd$gene == g & dd$cell_type == ct & dd$contrast == cn, ]
      genes[[paste(ds, state, g, ct, cn)]] <- data.frame(
        dataset = ds, state = state, gene = g, cell_type = ct, contrast = cn,
        ambient_rank = if (g %in% amb$gene) amb$rank[amb$gene == g] else NA,
        in_ambient_set = g %in% sets$ambient_set,
        lfc_before = if (nrow(b)) round(b$avg_log2FC, 2) else NA,
        padj_before = if (nrow(b)) signif(b$p_val_adj, 2) else NA,
        lfc_after = if (nrow(a)) round(a$avg_log2FC, 2) else NA,
        padj_after = if (nrow(a)) signif(a$p_val_adj, 2) else NA,
        contamination_call = any(calls$gene == g & calls$cell_type == ct & calls$timepoint == cn),
        stringsAsFactors = FALSE)
    }
  }
}

ov <- do.call(rbind, overview); rownames(ov) <- NULL
gn <- do.call(rbind, genes);    rownames(gn) <- NULL

# Side by side: one row per gene x lineage x contrast, before vs after doublets.
key <- c("dataset", "gene", "cell_type", "contrast")
wide <- merge(gn[gn$state == "before_doublets", setdiff(names(gn), "state")],
              gn[gn$state == "after_doublets",  setdiff(names(gn), "state")],
              by = key, suffixes = c(".pre", ".post"))
wide$call_changed <- wide$contamination_call.pre != wide$contamination_call.post

message("\n=== Overview ===")
print(ov[, 1:6], row.names = FALSE)
message("\n=== Contamination calls for the story genes that CHANGED with doublet removal ===")
ch <- wide[wide$call_changed, c(key, "contamination_call.pre", "contamination_call.post",
                                 "padj_before.pre", "padj_before.post", "padj_after.post")]
if (nrow(ch)) print(ch, row.names = FALSE) else message("  none - every call is the same")
message("\n=== Story-gene calls after doublet removal ===")
print(wide[wide$contamination_call.post | wide$contamination_call.pre,
           c(key, "ambient_rank.pre", "ambient_rank.post", "contamination_call.pre",
             "contamination_call.post")], row.names = FALSE)

write_xlsx(list(overview = ov, story_genes = wide), file.path(OUT_DIR, "doublet_comparison.xlsx"))
message("\nWritten: data_all/doublet_comparison.xlsx")
