# =============================================================================
# code_figures / 01: one journal-style figure per dataset.
#   DS=BLM   Rscript code_figures/01_build_figure.R   -> Figure1_Mouse_BLM
#   DS=Human ...                                       -> Figure2_Human_IPF
#   DS=LPS   ...                                       -> SuppFigure1_LPS
# =============================================================================
# Panel order (BLM and Human; LPS has no SoupX arm, so its SoupX panels drop
# out and the letters close up):
#   a  UMAP, uncorrected                 b  composition, uncorrected
#   c  volcano, B cells, uncorrected     d  volcano, endothelial cells, uncorrected
#   e  UMAP, DecontX                     f  composition, DecontX
#   g  UMAP, SoupX                       h  composition, SoupX
#   (key: cell types + volcano colours)
#   i  focus-gene dot plot, all cell types, every arm
#   j-m corrected volcanoes (B cells, then endothelial cells; DecontX, SoupX)
#   n  Contamination module score (top 50 soup genes): UMAP | box plots, disease
#   o  GSEA running score of an inflammation-type term significant before and
#      lost after every correction (gsea_pick), one column per arm
#   p  number of up / down GO terms per arm in cfg$count_cts
# Output: <V2_DIR>/<Figure>/<Figure>_full.png (600 dpi) + .pdf and
#         <V2_DIR>/<Figure>/panels/<letter>_<name>.png (600 dpi, printed size)
# =============================================================================

DS <- Sys.getenv("DS", "BLM")
# v2_style.R sits next to this script (falls back to code_figures/ when source()d)
HERE <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
HERE <- if (is.na(HERE)) "code_figures" else dirname(normalizePath(HERE))
source(file.path(HERE, "v2_style.R"))

cfg <- load_dataset(DS)
OUT <- file.path(V2, cfg$fig)
PAN <- file.path(OUT, "panels")
dir.create(PAN, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(PAN, "[.]png$", full.names = TRUE))   # no stale panels from an earlier layout
corr <- setdiff(names(cfg$arms), "Uncorrected")
three_arms <- length(corr) == 2

r1 <- cfg$recipients[1]; r2 <- cfg$recipients[2]
contam <- lapply(cfg$recipients, function(ct) union_calls(cfg, ct))   # gold = called by any method
names(contam) <- cfg$recipients
labs_for <- lapply(cfg$recipients, function(ct) volcano_labels(cfg, ct, contam[[ct]]))
names(labs_for) <- cfg$recipients
for (ct in cfg$recipients)
  message(sprintf("%s %s: %d contamination calls (any of %s); %s called: %s; labelled: %s",
                  DS, ct, length(contam[[ct]]), paste(corr, collapse = " + "), cfg$gene,
                  cfg$gene %in% contam[[ct]], paste(labs_for[[ct]], collapse = ", ")))

vol_title <- function(arm, ct) paste0(ct, ", ", if (arm == "Uncorrected") "uncorrected" else arm)

# --- Panels: list(name, plot, width mm, height mm) ---------------------------------
P <- list()
add <- function(name, plot, w, h) P[[name]] <<- list(plot = plot, w = w, h = h)
slug <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

add("UMAP_uncorrected",  umap_v2(cfg, "Uncorrected"), 45, 45)
add("Composition_uncorrected", sankey_v2(cfg, "Uncorrected"), 45, 45)
add(paste0("Volcano_", slug(r1), "_uncorrected"),
    volcano_v2(cfg, "Uncorrected", r1, contam[[r1]], labs_for[[r1]], vol_title("Uncorrected", r1)), 45, 45)
add(paste0("Volcano_", slug(r2), "_uncorrected"),
    volcano_v2(cfg, "Uncorrected", r2, contam[[r2]], labs_for[[r2]], vol_title("Uncorrected", r2)), 45, 45)
for (a in corr) {
  add(paste0("UMAP_", a), umap_v2(cfg, a), 45, 45)
  add(paste0("Composition_", a), sankey_v2(cfg, a), 45, 45)
}
add("Key_volcano", volcano_key(), 90, 5)    # one colour key shared by c and d
KEY_H <- key_height(cfg)
add("Key", key_v2(cfg), 180, KEY_H)
add(paste0("Dotplot_", cfg$gene), dotplot_v2(cfg), if (three_arms) 90 else 90, 48)
for (ct in cfg$recipients) for (a in corr)
  add(paste0("Volcano_", slug(ct), "_", a),
      volcano_v2(cfg, a, ct, contam[[ct]], labs_for[[ct]], vol_title(a, ct)), 45, 45)
add("Contamination_score", score_panel(cfg, DS, top = 50), 90, 50)
add("Alt_Enrichment_contamination_genes", enrichment_v2(cfg), 90, 50)   # previous panel n, unlettered
pick <- gsea_pick(cfg); term <- pick$term
gsea_nm <- paste0("GSEA_", slug(pick$ct), "_", sub(":", "", term))
GSEA_W <- 90
add(gsea_nm, gsea_v2(cfg, term, pick$ct), GSEA_W, 55)
add("Counts_up_GO_terms",   counts_v2(cfg, "up"),   180 - GSEA_W, 28)
add("Counts_down_GO_terms", counts_v2(cfg, "down", show_legend = FALSE), 180 - GSEA_W, 27)

# --- Letters, in reading order ------------------------------------------------------
order_names <- c("UMAP_uncorrected", "Composition_uncorrected",
                 paste0("Volcano_", slug(r1), "_uncorrected"), paste0("Volcano_", slug(r2), "_uncorrected"),
                 unlist(lapply(corr, function(a) c(paste0("UMAP_", a), paste0("Composition_", a)))),
                 paste0("Dotplot_", cfg$gene),
                 unlist(lapply(cfg$recipients, function(ct) paste0("Volcano_", slug(ct), "_", corr))),
                 "Contamination_score",
                 gsea_nm, "Counts_up_GO_terms")
letter <- setNames(letters[seq_along(order_names)], order_names)
letter["Counts_down_GO_terms"] <- letter[["Counts_up_GO_terms"]]   # one panel, two plots

# --- Each panel alone, at its printed size -----------------------------------------
for (nm in names(P)) {
  file <- if (nm %in% names(letter)) paste0(letter[[nm]], "_", nm) else nm
  if (nm == "Counts_down_GO_terms") file <- paste0(letter[[nm]], "2_", nm)
  if (nm == "Counts_up_GO_terms")   file <- paste0(letter[[nm]], "1_", nm)
  save_panel(P[[nm]]$plot, PAN, file, P[[nm]]$w, P[[nm]]$h)
}
message("Saved ", length(P), " panels to ", PAN)

# --- Assemble ------------------------------------------------------------------------
TAG <- theme(plot.tag = element_text(size = 8, face = "bold"), plot.tag.position = c(0, 1))
tagged <- function(nm) wrap_elements(full = P[[nm]]$plot) + labs(tag = letter[[nm]]) + TAG
untagged <- function(nm) wrap_elements(full = P[[nm]]$plot)
row <- function(nms, widths) wrap_plots(lapply(nms, function(n) if (n %in% names(letter)) tagged(n) else untagged(n)),
                                        nrow = 1, widths = widths)
counts_block <- wrap_elements(full = (P$Counts_up_GO_terms$plot / P$Counts_down_GO_terms$plot)) +
  labs(tag = letter[["Counts_up_GO_terms"]]) + TAG
v <- function(ct, a) paste0("Volcano_", slug(ct), "_", a)
# Row 1: the two uncorrected volcanoes share one colour key underneath, so both
# keep the same size.
cd_block <- wrap_plots(tagged(v(r1, "uncorrected")), tagged(v(r2, "uncorrected")), nrow = 1) /
  untagged("Key_volcano") + plot_layout(heights = c(45, 5))
row1 <- wrap_plots(tagged("UMAP_uncorrected"), tagged("Composition_uncorrected"), cd_block,
                   nrow = 1, widths = c(45, 45, 90))

if (three_arms) {
  rows <- list(
    row1,
    row(c("UMAP_DecontX", "Composition_DecontX", "UMAP_SoupX", "Composition_SoupX"), rep(45, 4)),
    untagged("Key"),
    row(c(paste0("Dotplot_", cfg$gene), v(r1, "DecontX"), v(r1, "SoupX")), c(90, 45, 45)),
    row(c(v(r2, "DecontX"), v(r2, "SoupX"), "Contamination_score"), c(45, 45, 90)),
    wrap_plots(tagged(gsea_nm), counts_block, nrow = 1, widths = c(GSEA_W, 180 - GSEA_W)))
  heights <- c(50, 45, KEY_H, 48, 50, 55)
} else {
  rows <- list(
    row1,
    row(c("UMAP_DecontX", "Composition_DecontX", paste0("Dotplot_", cfg$gene)), c(45, 45, 90)),
    untagged("Key"),
    row(c(v(r1, "DecontX"), v(r2, "DecontX"), "Contamination_score"), c(45, 45, 90)),
    wrap_plots(tagged(gsea_nm), counts_block, nrow = 1, widths = c(GSEA_W, 180 - GSEA_W)))
  heights <- c(50, 48, KEY_H, 50, 55)
}
fig <- wrap_plots(rows, ncol = 1, heights = heights)
H <- sum(heights)
for (ext in c("png", "pdf"))
  ggsave(file.path(OUT, paste0(cfg$fig, "_full.", ext)), fig, width = 180 * MM, height = H * MM,
         dpi = DPI, bg = "white", device = if (ext == "pdf") cairo_pdf else NULL)
message(sprintf("Saved %s_full (180 x %.0f mm, PNG %d dpi + PDF)", cfg$fig, H, DPI))
