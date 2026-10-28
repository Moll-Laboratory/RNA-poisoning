# =============================================================================
# Shared config for the cross-dataset analyses in code_all/. Sourced, never run.
# =============================================================================
# One entry per dataset, so every analysis in this folder runs on all three the
# same way. Everything here reads the small caches written by each dataset's
# 03/03b/04 scripts - no Seurat object is ever loaded from code_all/.
#
#   BLM    mouse bleomycin fibrosis (GSE280003), the primary dataset
#   LPS    mouse LPS injury, non-fibrotic control (GSE280003)
#   Human  human IPF lung, 3 + 3 subjects (GSE136831)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

BASE_DIR <- "E:/solo-project-rna-contamination"

# Where the dataset caches are read from. Defaults to the project; set
# DATA_ROOT=E:/solo-project-rna-contamination/_pre_doublets to rerun an analysis
# on the pre-doublet snapshot (its outputs then stay inside the snapshot).
DATA_ROOT <- Sys.getenv("DATA_ROOT", BASE_DIR)
OUT_DIR  <- file.path(DATA_ROOT, "data_all")       # tables from code_all/
FIG_DIR  <- file.path(DATA_ROOT, "figures_all")    # figures from code_all/
dir.create(OUT_DIR, showWarnings = FALSE)
dir.create(FIG_DIR, showWarnings = FALSE)

LFC_CUT  <- 0.58   # project DEG convention: |log2FC| > 0.58, padj < 0.05
PADJ_CUT <- 0.05
LYMPHOID <- c("B cells", "T cells", "NK cells")   # the recipient lineages

DATASETS <- list(
  BLM = list(
    label     = "Mouse bleomycin (GSE280003)",
    data_dir  = file.path(DATA_ROOT, "data"),
    style     = file.path(BASE_DIR, "code", "figure_style.R"),
    species   = "mouse",
    sample    = "sample_id",          # biological replicate column in cells_*.rds
    contrasts = c("D07", "D14"),      # each vs D00
    main      = "D14",                # the fibrotic peak
    # Lineages whose expansion vs per-cell induction Task 3 decomposes, with the
    # transcript that makes each one the soup source in this dataset.
    sources   = list(Macrophages = "Spp1", Monocytes = "Spp1", Neutrophils = "S100a8")),
  LPS = list(
    label     = "Mouse LPS (GSE280003)",
    data_dir  = file.path(DATA_ROOT, "data_LPS"),
    style     = file.path(BASE_DIR, "code_LPS", "figure_style.R"),
    species   = "mouse",
    sample    = "sample_id",
    contrasts = c("D03", "D06", "D15"),
    main      = "D06",                # the timepoint Supp Fig 4 shows
    sources   = list(Neutrophils = "S100a8", Macrophages = "Spp1", Monocytes = "Spp1")),
  Human = list(
    label     = "Human IPF (GSE136831)",
    data_dir  = file.path(DATA_ROOT, "data_GSE136831"),
    style     = file.path(BASE_DIR, "code_GSE136831", "figure_style.R"),
    species   = "human",
    sample    = "subject",            # libraries are technical; subjects are the replicates
    contrasts = "IPF",                # IPF vs Control
    main      = "IPF",
    sources   = list(Macrophages = "CCL18", `Alveolar macrophages` = "CCL18", Monocytes = "CCL18"))
)


# --- Loaders ------------------------------------------------------------------

cache <- function(ds, file) readRDS(file.path(DATASETS[[ds]]$data_dir, "cache", file))
data_file <- function(ds, file) readRDS(file.path(DATASETS[[ds]]$data_dir, file))

# Colours and orders from each dataset's own figure_style.R, so new figures match
# the manuscript figures. Sourced into a private environment.
style_of <- function(ds) {
  e <- new.env()
  sys.source(DATASETS[[ds]]$style, envir = e)
  e
}

# DEG table with one common "contrast" column (mouse caches call it timepoint).
degs_of <- function(ds, arm) {
  d <- cache(ds, paste0("degs_", arm, ".rds"))
  if (!"contrast" %in% names(d)) d$contrast <- d$timepoint
  d
}

# The strict contamination calls (up before, n.s. after, in the ambient set) as
# one table: gene, cell_type, contrast.
contamination_calls <- function(ds, arm = "decontx") {
  s <- data_file(ds, paste0("contamination_sets_", arm, ".rds"))
  d <- switch(ds,
    BLM   = rbind(s$D07, s$D14),
    LPS   = s$strict,
    Human = transform(s$IPF, timepoint = "IPF"))
  data.frame(gene = d$gene, cell_type = d$cell_type, contrast = d$timepoint,
             stringsAsFactors = FALSE)
}


# --- Gene-set libraries and over-representation ---------------------------------
# The same Enrichr libraries and the same hypergeometric test as 04b_pathways.R,
# so results here line up with the manuscript's panel F.

LIBRARIES <- function(species) c(
  `Cell type` = "PanglaoDB_Augmented_2021",
  Pathway     = if (species == "mouse") "WikiPathways_2024_Mouse" else "WikiPathways_2024_Human",
  `GO BP`     = "GO_Biological_Process_2023")

GMT_DIR <- file.path(OUT_DIR, "genesets")
dir.create(GMT_DIR, showWarnings = FALSE)

read_gmt <- function(lib) {
  f <- file.path(GMT_DIR, paste0(lib, ".txt"))
  if (!file.exists(f))
    download.file(paste0("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=", lib),
                  f, mode = "wb", quiet = TRUE)
  lines <- readLines(f, warn = FALSE)
  sets  <- lapply(strsplit(lines, "\t"), function(x) unique(toupper(sub(",.*$", "", x[-(1:2)]))))
  names(sets) <- sapply(strsplit(lines, "\t"), `[`, 1)
  lapply(sets, function(s) s[nzchar(s)])
}

# Soup housekeeping (mito, ribosomal, predicted genes, haemoglobin): abundant in
# every soup, uninformative about cell type, so removed from every query.
housekeeping <- function(g) grepl("^(MT-|RP[SL][0-9]|MRP[SL][0-9]|GM[0-9]|AY[0-9]|HB[AB])", toupper(g))

# One-sided hypergeometric test against an explicit background, BH over every
# term tested in the library. Returns all terms with >= min_overlap hits.
ora <- function(query, universe, sets, min_overlap = 3, min_size = 5, max_size = 1000) {
  query    <- unique(toupper(query))
  universe <- unique(toupper(universe))
  query    <- intersect(query[!housekeeping(query)], universe)
  sets     <- lapply(sets, intersect, universe)
  sets     <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  if (length(query) < min_overlap) return(NULL)

  hits <- lapply(sets, intersect, query)
  k    <- lengths(hits)
  p    <- phyper(k - 1, lengths(sets), length(universe) - lengths(sets), length(query),
                 lower.tail = FALSE)
  res <- data.frame(term = names(sets), overlap = k, set_size = lengths(sets), p = p,
                    padj = p.adjust(p, "BH"),
                    odds_ratio = (k / length(query)) / (lengths(sets) / length(universe)),
                    genes = vapply(hits, function(h) paste(sort(h), collapse = ";"), ""),
                    stringsAsFactors = FALSE, row.names = NULL)
  res$query_size <- length(query)
  res <- res[res$overlap >= min_overlap, ]
  res[order(res$p), ]
}

# Drop the " WP1234" / " (GO:0001234)" suffixes for plot labels.
short_term <- function(x) sub(" \\(GO:[0-9]+\\)$", "", sub(" WP[0-9]+$", "", x))


# --- Cell-type composition and the alluvial bar plot ----------------------------
# Shared by 02_cell_proportions.R and code/18_composition_arms.R so every
# composition plot is computed and drawn the same way.

# Per-sample counts and shares, and the mean of the per-sample shares per
# condition (renormalised to sum to 1) - every replicate weighs the same however
# many cells it yielded. `cells` needs sample, condition (factor) and cell_type.
composition <- function(cells, ct_levels) {
  n <- as.data.frame(table(sample = cells$sample, cell_type = cells$cell_type), stringsAsFactors = FALSE)
  n <- merge(n, unique(cells[, c("sample", "condition")]), by = "sample")
  n$total <- ave(n$Freq, n$sample, FUN = sum)
  n$prop  <- n$Freq / n$total
  n$cell_type <- factor(n$cell_type, levels = ct_levels)
  m <- aggregate(prop ~ condition + cell_type, n, mean)
  m$prop <- ave(m$prop, m$condition, FUN = function(x) x / sum(x))
  list(per_sample = n, mean_prop = m)
}

# Stacked bars joined by alluvial flows, black contour on every block, % label on
# blocks of >= 4% (black text on light fills, white on dark).
alluvial_plot <- function(mean_prop, colours, cond_lab, title = "Cell-type composition") {
  suppressPackageStartupMessages(library(ggalluvial))
  # Blank labels (not a subset of rows) keep the text stacked exactly like the bars.
  mean_prop$lab <- ifelse(mean_prop$prop >= 0.04, sprintf("%.0f%%", 100 * mean_prop$prop), "")
  lum <- apply(col2rgb(colours) / 255, 2, function(v) sum(v * c(0.299, 0.587, 0.114)))
  mean_prop$lab_col <- ifelse(lum[as.character(mean_prop$cell_type)] > 0.55, "black", "white")

  # Legend from an invisible layer holding EVERY level: a cell type absent from
  # this plot still gets a filled key, so plots with different cell types carry
  # identical legends (patchwork then collects them into one).
  keys <- data.frame(condition = levels(mean_prop$condition)[1], prop = 0,
                     cell_type = factor(levels(mean_prop$cell_type), levels = levels(mean_prop$cell_type)))

  ggplot(mean_prop, aes(condition, prop, alluvium = cell_type, stratum = cell_type,
                        fill = cell_type)) +
    # Under ggplot2 4.0, ggalluvial draws no flows with its default xspline curve
    # or with colour = NA - hence curve_type and no outline argument on the flows.
    geom_flow(alpha = 0.3, width = 0.5, curve_type = "sigmoid", show.legend = FALSE) +
    geom_stratum(width = 0.5, colour = "black", linewidth = 0.3, show.legend = FALSE) +
    geom_text(stat = "stratum", aes(label = lab, colour = lab_col), size = 2.6, fontface = "bold") +
    geom_point(data = keys, aes(condition, prop, fill = cell_type), inherit.aes = FALSE,
               shape = 22, alpha = 0, show.legend = TRUE) +
    scale_colour_identity() +
    scale_fill_manual(values = colours, name = "Cell type", drop = FALSE,
                      guide = guide_legend(override.aes = list(alpha = 1, size = 4.2, colour = "black",
                                                                stroke = 0.4))) +
    scale_x_discrete(labels = cond_lab, expand = expansion(add = 0.4)) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0),
                       breaks = seq(0, 1, 0.25)) +
    labs(title = title, x = NULL, y = "Share of cells (mean of samples)") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text = element_text(colour = "black"),
          axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(colour = "black"),
          legend.title = element_text(face = "bold", size = 9),
          legend.key.size = unit(0.38, "cm"),
          legend.key = element_rect(colour = "black", linewidth = 0.3))
}


# --- Saving -------------------------------------------------------------------
# Every figure from code_all/ gets PNG at 600 dpi (Task 6) plus a PDF.
save_all <- function(plot, name, width, height, dir = FIG_DIR) {
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 600, bg = "white", limitsize = FALSE)
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width, height = height,
         bg = "white", limitsize = FALSE)
  message("  saved ", name, " (", width, " x ", height, " in)")
}
