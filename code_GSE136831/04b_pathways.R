# =============================================================================
# Script 04b (GSE136831): Pathway / cell-type enrichment of the contamination genes.
# =============================================================================
# Question: do the contamination genes look like a (fibrotic) macrophage program?
#
# Libraries are fixed up front, not chosen after seeing results:
#   PanglaoDB_Augmented_2021   which cell type the genes mark
#   WikiPathways_2024_Human    which pathways they belong to
# Downloaded from Enrichr so terms match the Enrichr website exactly.
#
# Test: one-sided hypergeometric (over-representation), BH-adjusted. Background =
# every gene tested for DE in this dataset, not the whole genome, so enrichment
# is not inflated by genes that could never have been called.
# Input: unique IPF contamination genes, minus mito / ribosomal / predicted genes
# (they are soup housekeeping, not cell-type program).
#
# Writes data/pathways_<ARM>.rds (read by 05_figures.R) and pathways_<ARM>.xlsx.
# =============================================================================

ARM <- "decontx"
if (nzchar(Sys.getenv("ARM"))) ARM <- Sys.getenv("ARM")

suppressPackageStartupMessages(library(writexl))

BASE_DIR  <- "E:/solo-project-rna-contamination"
DATA_DIR  <- file.path(BASE_DIR, "data_GSE136831")
CACHE_DIR <- file.path(DATA_DIR, "cache")
GMT_DIR   <- file.path(DATA_DIR, "genesets")
dir.create(GMT_DIR, showWarnings = FALSE)

LIBRARIES <- c(`Cell type` = "PanglaoDB_Augmented_2021", Pathway = "WikiPathways_2024_Human")
MIN_OVERLAP <- 3

# --- Gene sets from Enrichr --------------------------------------------------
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

# --- Query and background (Enrichr symbols are upper case) -------------------
housekeeping <- function(g) grepl("^(MT-|RP[SL][0-9]|MRP[SL][0-9]|GM[0-9]|AY[0-9]|HB[AB])", g)

sets     <- readRDS(file.path(DATA_DIR, paste0("contamination_sets_", ARM, ".rds")))
universe <- unique(toupper(readRDS(file.path(CACHE_DIR, "degs_none.rds"))$gene))
query    <- unique(toupper(sets$IPF$gene))
query    <- intersect(query[!housekeeping(query)], universe)
message(sprintf("Query: %d contamination genes (IPF vs Control, housekeeping removed) | background: %d genes",
                length(query), length(universe)))

# --- Over-representation test -------------------------------------------------
enrich <- function(lib_label, lib) {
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
  # BH over every term tested in this library, not only those with >= 3 hits.
  res$padj <- p.adjust(c(res$p, rep(1, length(gs) - nrow(res))), "BH")[seq_len(nrow(res))]
  res$odds_ratio <- (res$overlap / length(query)) / (res$set_size / length(universe))
  res[order(res$p), ]
}

res <- do.call(rbind, Map(enrich, names(LIBRARIES), LIBRARIES))
rownames(res) <- NULL

# --- Enrichr combined score ---------------------------------------------------
# Enrichr's combined score is ln(p) x z-score, where z comes from their own
# permutation tables - it cannot be reproduced offline, so it is fetched from the
# API. NOTE: Enrichr scores against its own whole-library background, not the
# DE-tested background used above, so its p-values differ from ours by design.
suppressPackageStartupMessages(library(httr))

# Both endpoints answer as text/html, so always parse the body as text. Enrichr
# rate-limits, hence the pause and the retries.
enrichr_scores <- function(genes, lib, tries = 3) {
  for (attempt in seq_len(tries)) {
    out <- tryCatch({
      post <- POST("https://maayanlab.cloud/Enrichr/addList",
                   body = list(list = paste(genes, collapse = "\n"), description = "contamination"),
                   encode = "multipart")
      id <- jsonlite::fromJSON(content(post, "text", encoding = "UTF-8"))$userListId
      stopifnot(length(id) == 1, !is.na(id))
      Sys.sleep(1)
      got  <- GET("https://maayanlab.cloud/Enrichr/enrich",
                  query = list(userListId = id, backgroundType = lib))
      rows <- jsonlite::fromJSON(content(got, "text", encoding = "UTF-8"),
                                 simplifyVector = FALSE)[[lib]]
      stopifnot(length(rows) > 0)
      do.call(rbind, lapply(rows, function(r) data.frame(
        term = r[[2]], enrichr_p = r[[3]], enrichr_z = r[[4]],
        combined_score = r[[5]], enrichr_padj = r[[7]], stringsAsFactors = FALSE)))
    }, error = function(e) { message("  Enrichr attempt ", attempt, " failed for ", lib,
                                     ": ", conditionMessage(e)); NULL })
    if (!is.null(out)) return(out)
    Sys.sleep(3)
  }
  message("  Enrichr gave no combined scores for ", lib)
  NULL
}

for (lib in LIBRARIES) {
  sc <- enrichr_scores(query, lib)
  if (is.null(sc)) next
  i <- res$source == lib
  res[i, c("combined_score", "enrichr_p", "enrichr_padj")] <-
    sc[match(res$term[i], sc$term), c("combined_score", "enrichr_p", "enrichr_padj")]
}

# --- Macrophage marker genes, for the volcano label set ----------------------
# The PanglaoDB "Macrophages" genes that are contamination here, ordered by how
# much of the soup they are (ambient rank = contamination importance).
amb <- readRDS(file.path(DATA_DIR, paste0("ambient_profile_", ARM, ".rds")))
mac <- res[res$term == "Macrophages" & res$source == "PanglaoDB_Augmented_2021", ]
mac_genes <- if (nrow(mac)) {
  g <- setNames(amb$gene, toupper(amb$gene))[strsplit(mac$genes[1], ";")[[1]]]
  unname(g[order(amb$rank[match(g, amb$gene)])])
} else character(0)

saveRDS(list(results = res, query = query, universe_size = length(universe),
             macrophage_genes = mac_genes),
        file.path(DATA_DIR, paste0("pathways_", ARM, ".rds")))
write_xlsx(split(res, res$library), file.path(DATA_DIR, paste0("pathways_", ARM, ".xlsx")))
message("\nPanglaoDB Macrophages genes by contamination importance:\n  ",
        paste(mac_genes, collapse = ", "))

for (l in names(LIBRARIES)) {
  message("\nTop 10 - ", l, " (", LIBRARIES[l], "):")
  print(head(res[res$library == l, c("term", "overlap", "set_size", "odds_ratio", "padj")], 10), row.names = FALSE)
}
