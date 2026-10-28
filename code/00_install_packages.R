# =============================================================================
# Script 00: Install dependencies. Run ONCE.
# =============================================================================

cran <- c("Seurat", "harmony", "SoupX", "dplyr", "ggplot2", "ggrepel",
          "patchwork", "writexl", "Matrix", "R.utils", "BiocManager")

bioc <- c("celda", "SingleCellExperiment", "SingleR", "celldex",
          "glmGamPoi", "biomaRt", "BiocParallel")

# Install only what is missing, so re-running is cheap.
new_cran <- setdiff(cran, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran, repos = "https://cloud.r-project.org")

new_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

# presto gives FindMarkers a 10-100x speedup and Seurat v5 auto-detects it.
# It is not on CRAN, so it needs the GitHub install.
if (!requireNamespace("presto", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("immunogenomics/presto")
}

# Report what actually ended up installed.
for (p in c(cran, bioc, "presto")) {
  message(sprintf("%-22s %s", p,
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING"))
}
