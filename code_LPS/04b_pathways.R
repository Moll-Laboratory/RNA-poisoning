# =============================================================================
# Script 04b (LPS): Cell-type and pathway enrichment of the artefact genes.
# =============================================================================
# Question: in an injury that never becomes fibrotic, do the artefact genes
# still look like a macrophage program?
#
# Libraries are fixed up front, not chosen after seeing results:
#   PanglaoDB_Augmented_2021   which cell type the genes mark
#   WikiPathways_2024_Mouse    which pathways they belong to
#
# Test: one-sided hypergeometric (over-representation), BH-adjusted. Background =
# every gene tested for DE in this dataset, not the whole genome.
#
# Two queries, the two flags from 04_contamination.R:
#   strict   removed by DecontX and in the ambient set (correction-dependent)
#   foreign  expression dominated by another lineage (correction-free)
# Mito / ribosomal / predicted genes are dropped from both: they are soup
# housekeeping, not a cell-type program.
#
# Unlike the bleomycin script this one does not fetch Enrichr combined scores;
# the supplementary figure ranks by our own padj and nothing else needs them.
#
# Writes data_LPS/pathways_<ARM>.rds and pathways_<ARM>.xlsx.
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages(library(writexl))

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_LPS")
CACHE_DIR <- file.path(DATA_DIR, "cache")
GMT_DIR   <- file.path(BASE_DIR, "data", "genesets")   # reuse the bleomycin downloads
dir.create(GMT_DIR, showWarnings = FALSE, recursive = TRUE)

LIBRARIES   <- c(`Cell type` = "PanglaoDB_Augmented_2021", Pathway = "WikiPathways_2024_Mouse")
MIN_OVERLAP <- 3

read_library <- function(lib) {
  f <- file.path(GMT_DIR, paste0(lib, ".txt"))
  if (!file.exists(f))
    download.file(paste0("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=", lib),
                  f, mode = "wb", quiet = TRUE)
  lines <- readLines(f, warn = FALSE)
  sets  <- lapply(strsplit(lines, "\t"), function(x) unique(toupper(sub(",.*$", "", x[-(1:2)]))))
  names(sets) <- sapply(strsplit(lines, "\t"), `[`, 1)
  lapply(sets, function(s) s[nzchar(s)])
}

housekeeping <- function(g) grepl("^(MT-|RP[SL][0-9]|MRP[SL][0-9]|GM[0-9]|AY[0-9]|HB[AB])", g)

sets     <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))
universe <- unique(toupper(readRDS(file.path(CACHE_DIR, "degs_none.rds"))$gene))

clean <- function(genes) {
  q <- unique(toupper(genes))
  intersect(q[!housekeeping(q)], universe)
}

QUERIES <- list(strict  = clean(sets$strict$gene),
                foreign = clean(sets$foreign$gene))
message(sprintf("Background: %d DE-tested genes", length(universe)))
for (q in names(QUERIES)) message(sprintf("  query %-8s %d genes", q, length(QUERIES[[q]])))

# --- Over-representation test -------------------------------------------------
enrich <- function(query, lib_label, lib) {
  gs <- lapply(read_library(lib), intersect, universe)
  gs <- gs[lengths(gs) >= 5 & lengths(gs) <= 1000]
  res <- do.call(rbind, lapply(names(gs), function(term) {
    hits <- intersect(query, gs[[term]])
    if (length(hits) < MIN_OVERLAP) return(NULL)
    data.frame(library = lib_label, source = lib, term = term,
               overlap = length(hits), set_size = length(gs[[term]]),
               p = phyper(length(hits) - 1, length(gs[[term]]), length(universe) - length(gs[[term]]),
                          length(query), lower.tail = FALSE),
               genes = paste(sort(hits), collapse = ";"), stringsAsFactors = FALSE)
  }))
  if (is.null(res)) return(NULL)
  # BH over every term tested in this library, not only those with >= 3 hits.
  res$padj <- p.adjust(c(res$p, rep(1, length(gs) - nrow(res))), "BH")[seq_len(nrow(res))]
  res$odds_ratio <- (res$overlap / length(query)) / (res$set_size / length(universe))
  res[order(res$p), ]
}

run_query <- function(query) {
  r <- do.call(rbind, Map(function(l, lib) enrich(query, l, lib), names(LIBRARIES), LIBRARIES))
  rownames(r) <- NULL
  r
}

res         <- run_query(QUERIES$strict)
res_foreign <- run_query(QUERIES$foreign)

# --- Macrophage marker genes, for the volcano label set ----------------------
# The PanglaoDB "Macrophages" genes that are contamination here, ordered by how
# much of the soup they are (ambient rank = contamination importance).
amb <- readRDS(file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))
mac <- res[res$term == "Macrophages" & res$source == "PanglaoDB_Augmented_2021", ]
mac_genes <- if (!is.null(mac) && nrow(mac)) {
  g <- setNames(amb$gene, toupper(amb$gene))[strsplit(mac$genes[1], ";")[[1]]]
  unname(g[order(amb$rank[match(g, amb$gene)])])
} else character(0)

saveRDS(list(results = res, results_foreign = res_foreign, queries = QUERIES,
             universe_size = length(universe), macrophage_genes = mac_genes),
        file.path(DATA_DIR, paste0("pathways_", ARM, ".rds")))
write_xlsx(c(split(res, res$library),
             setNames(split(res_foreign, res_foreign$library),
                      paste0("foreign_", names(split(res_foreign, res_foreign$library))))),
           file.path(DATA_DIR, paste0("pathways_", ARM, ".xlsx")))

message("\nPanglaoDB Macrophages genes by contamination importance:\n  ",
        paste(mac_genes, collapse = ", "))

for (l in names(LIBRARIES)) {
  message("\nTop 10 - ", l, " (strict set):")
  print(head(res[res$library == l, c("term", "overlap", "set_size", "odds_ratio", "padj")], 10),
        row.names = FALSE)
  message("Top 5 - ", l, " (lineage-foreign set):")
  print(head(res_foreign[res_foreign$library == l, c("term", "overlap", "set_size", "odds_ratio", "padj")], 5),
        row.names = FALSE)
}
message("\nNext: 05_figures.R with ARM = \"", ARM, "\"")
