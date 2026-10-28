# =============================================================================
# code_all/01: Does the soup look the same in every lineage? (Task 2)
# =============================================================================
# Question: take the genes that contribute most to the ambient RNA, and ask
# which cell type they come from. Is the whole soup (removed from all cells)
# different from what contaminates T, B or NK cells specifically?
#
# Three kinds of gene list per dataset, all from the DecontX arm:
#   Whole soup        top 200 genes by counts removed from ALL cells
#   Soup in <type>    top 200 genes by counts removed from that lineage alone
#                     (03b_ambient_profile.R, ambient_by_celltype_decontx.rds)
#   False DEGs <type> the strict contamination calls in that lineage (04, any
#                     contrast) - the genes that actually changed the result
# 200 is fixed before looking: about the top 10% of the 80% ambient set, and
# the size at which an over-representation test is still specific.
#
# Each list is tested against PanglaoDB (which cell type do the genes mark?) and
# WikiPathways, with the same test and background as 04b_pathways.R.
# Similarity of each lineage's soup to the whole soup is reported two ways:
# Spearman correlation of the per-gene removed fractions, and the overlap of
# the two top-200 lists.
#
# Writes data_all/soup_vs_lineage.xlsx and figures_all/SoupVsLineage_*.
# =============================================================================

source("E:/solo-project-rna-contamination/code_all/datasets.R")
suppressPackageStartupMessages(library(writexl))

TOP_N   <- 200
N_TERMS <- c(`Cell type` = 5, Pathway = 4)   # top terms per list shown in the figure

results <- list(); similarity <- list(); plots <- list()

for (ds in names(DATASETS)) {
  cfg <- DATASETS[[ds]]
  message("\n=== ", cfg$label, " ===")

  amb  <- data_file(ds, "ambient_profile_decontx.rds")
  byct <- data_file(ds, "ambient_by_celltype_decontx.rds")
  universe <- unique(degs_of(ds, "none")$gene)       # every gene tested for DE
  calls    <- contamination_calls(ds)

  # Top genes by removed counts, soup housekeeping excluded before ranking.
  top_genes <- function(removed) {
    removed <- removed[!housekeeping(names(removed)) & removed > 0]
    head(names(sort(removed, decreasing = TRUE)), TOP_N)
  }
  whole <- setNames(amb$removed, amb$gene)

  lists <- list(`Whole soup` = top_genes(whole))
  for (ct in intersect(LYMPHOID, colnames(byct$removed)))
    lists[[paste("Soup in", ct)]] <- top_genes(byct$removed[, ct])
  for (ct in LYMPHOID)
    lists[[paste("False DEGs", ct)]] <- unique(calls$gene[calls$cell_type == ct])

  # --- Similarity of each lineage's soup to the whole soup ---------------------
  frac <- function(v) v / sum(v)
  for (ct in intersect(LYMPHOID, colnames(byct$removed))) {
    v  <- byct$removed[names(whole), ct]
    ok <- (whole + v) > 0
    similarity[[paste(ds, ct)]] <- data.frame(
      dataset = ds, cell_type = ct,
      cells = as.integer(byct$n_cells[ct]),
      share_of_soup_removed_here = round(sum(v) / sum(whole), 4),
      spearman_vs_whole_soup = round(cor(frac(whole)[ok], frac(v)[ok], method = "spearman"), 3),
      top200_shared_with_whole_soup = length(intersect(lists$`Whole soup`, lists[[paste("Soup in", ct)]])),
      top10_in_this_lineage = paste(head(lists[[paste("Soup in", ct)]], 10), collapse = ", "),
      stringsAsFactors = FALSE)
  }
  print(do.call(rbind, similarity[grepl(paste0("^", ds, " "), names(similarity))])[, 2:6], row.names = FALSE)

  # --- Enrichment of every list ---------------------------------------------------
  libs <- LIBRARIES(cfg$species)[c("Cell type", "Pathway")]
  gmts <- lapply(libs, read_gmt)
  res <- do.call(rbind, lapply(names(lists), function(q) do.call(rbind, lapply(names(libs), function(l) {
    r <- ora(lists[[q]], universe, gmts[[l]])
    if (is.null(r) || !nrow(r)) return(NULL)
    cbind(dataset = ds, list = q, library = l, r)
  }))))
  results[[ds]] <- res

  for (q in names(lists)) {
    top <- head(res[res$list == q & res$library == "Cell type", ], 3)
    message(sprintf("  %-22s n = %3d | top cell types: %s", q, length(lists[[q]]),
                    if (nrow(top)) paste(sprintf("%s (padj %.1e)", top$term, top$padj), collapse = "; ") else "-"))
  }

  # --- Figure: one dot plot per library, lists on x --------------------------------
  # Terms = the union of each list's top terms, so every list shows its own best
  # hits and how the other lists score on them. Empty = fewer than 3 genes overlap.
  dot <- function(l) {
    d <- res[res$library == l, ]
    keep <- unique(unlist(lapply(split(d, d$list), function(x) head(x$term, N_TERMS[[l]]))))
    d <- d[d$term %in% keep, ]
    d$term <- factor(short_term(d$term), levels = rev(unique(short_term(keep))))
    d$list <- factor(d$list, levels = names(lists))
    ggplot(d, aes(list, term)) +
      geom_point(aes(size = overlap, colour = pmin(-log10(padj), 20))) +
      geom_point(data = d[d$padj >= PADJ_CUT, ], shape = 4, size = 1, colour = "grey30") +
      scale_colour_gradient(low = "#D6EAF8", high = "#1B4F72", name = "-log10 padj\n(capped at 20)") +
      scale_size_area(max_size = 5, name = "genes") +
      scale_x_discrete(drop = FALSE) +
      labs(title = paste0(l, if (l == "Cell type") " (PanglaoDB 2021)" else " (WikiPathways 2024)"),
           x = NULL, y = NULL) +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 40, hjust = 1),
            plot.title = element_text(hjust = 0.5, face = "bold"))
  }
  plots[[ds]] <- (dot("Cell type") / dot("Pathway")) +
    plot_layout(heights = c(1.1, 1)) +
    plot_annotation(title = paste0("Soup composition by recipient lineage - ", cfg$label),
                    caption = "x = not significant (padj >= 0.05). Lists: top 200 genes by DecontX-removed counts (all cells / one lineage) and the strict false-DEG calls.",
                    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5),
                                  plot.caption = element_text(size = 7, colour = "grey40")))
  save_all(plots[[ds]], paste0("SoupVsLineage_", ds), width = 9, height = 9)
}

sim <- do.call(rbind, similarity); rownames(sim) <- NULL
write_xlsx(c(list(similarity = sim), lapply(results, function(r) r[r$padj < 0.25, ])),
           file.path(OUT_DIR, "soup_vs_lineage.xlsx"))
saveRDS(list(results = results, similarity = sim), file.path(OUT_DIR, "soup_vs_lineage.rds"))
message("\nWritten: data_all/soup_vs_lineage.xlsx, figures_all/SoupVsLineage_*")
