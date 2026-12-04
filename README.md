# RNA-poisoning
RStudio scripts evaluating how disease-associated ambient RNA poisons transcriptomic datasets.

# Abstract

Single-cell RNA sequencing (scRNA-seq) has enabled profiling of cell populations at unprecedented resolution. Datasets and atlases are now widely shared and reused, so they need rigorous quality control, especially for artifacts that mimic biology. In droplet-based scRNA-seq, ambient RNA released during tissue dissociation can be encapsulated with intact cells and wrongly assigned to them. Importantly, RNA contamination is assumed to be uniform. Here, we show that ambient RNA is not homogeneous but highly dependent on disease-relevant cell types and transcripts. As a result, the ambient contamination mimics plausible biological pathways and imprints disease signatures onto unrelated cells. For instance, in pulmonary fibrosis, pro-fibrotic macrophages contaminate multiple non-macrophage populations, whereas in LPS-induced lung inflammation, neutrophil granule transcripts dominate the contaminating pool instead. These findings are replicated in mouse and human datasets and extend to a public cell atlas. Two independent methods, SoupX and DecontX, agree on the affected genes and populations of origin. Ambient RNA correction should therefore be a required step before differential analysis and atlas deposition.

# Code

| Folder | Dataset |
|---|---|
| `code/` | GSE280003, mouse bleomycin lung fibrosis (CD45+) |
| `code_LPS/` | Mouse LPS-induced lung inflammation |
| `code_GSE136831/` | Human IPF lung (3 Control + 3 IPF) |
| `code_all/` | Cross-dataset analyses |
| `code_figures/` | The manuscript figures (Fig 1, Fig 2, Supp Fig 1) |

Scripts in each folder are numbered in run order (download, doublets, pipeline with DecontX / SoupX, extraction, contamination calls, figures).

## Figures

One journal-format figure per dataset (180 mm wide, 7 pt text), each comparing the uncorrected data with DecontX and SoupX. All three are built by `code_figures/01_build_figure.R`; `DS` picks the dataset.

| Figure | Dataset | Contaminating source | Command |
|---|---|---|---|
| Fig 1 | Mouse bleomycin lung fibrosis, D14 vs Control | Pro-fibrotic macrophages (Spp1) | `DS=BLM Rscript code_figures/01_build_figure.R` |
| Fig 2 | Human IPF lung, IPF vs Control | Pro-fibrotic macrophages (CCL18) | `DS=Human Rscript code_figures/01_build_figure.R` |
| Supp Fig 1 | Mouse LPS lung inflammation, D6 vs Control (no SoupX arm) | Neutrophils (S100a8 / S100a9) | `DS=LPS Rscript code_figures/01_build_figure.R` |

Panels (Fig 1 and 2; Supp Fig 1 has the same order without the SoupX panels):
a, e, g cell-type UMAPs (uncorrected, DecontX, SoupX); b, f, h cell-type composition; c, d volcanoes before correction (B cells and a structural cell type); i focus-gene dot plot across all cell types and arms; j-m the same volcanoes after correction; n contamination module score (top 50 contamination genes) on the UMAP and per cell type; o GSEA of an inflammation-related GO term before and after correction; p number of significant up / down GO terms per cell type and arm.

Run order, after scripts 01-04b of `code/`, `code_LPS/` and `code_GSE136831/`:

1. `code_figures/00_gsea_all_datasets.R` - GO BP GSEA per dataset, arm and cell type (~25 min)
2. `code_figures/03_contamination_score.R` with `DS=BLM|Human|LPS TOP=50` - contamination module score (loads one Seurat object)
3. `code_figures/01_build_figure.R` with `DS=BLM|Human|LPS` - the figure (~2 min each)
4. optional: `code_figures/04_contamination_score_plots.R` - extra versions of panel n

`bash code_figures/run_all.sh` runs all of it and skips steps whose outputs already exist. Shared style and panel functions are in `code_figures/v2_style.R`.

Set the environment variable `BASE_DIR` to the project folder that holds the `data*/` folders; outputs go to `$BASE_DIR/test-figures-v2/` (change with `V2_DIR`). Data are downloaded from GEO (GSE280003, GSE136831) and are not stored in this repository.

### Earlier figure set

The previous layout (Fig 1-2 and Supp Figs 1-9, one figure per correction method) is still produced by the `05_*` scripts of each dataset folder: `bash rerun_doublets_heavy.sh` (Seurat objects), then `bash rerun_doublets_light.sh` (caches, figures, A4 set); `render_A4.sh` renders the A4 versions. Those scripts set `BASE_DIR` at the top of each file.


