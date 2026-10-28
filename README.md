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

Scripts in each folder are numbered in run order (download, doublets, pipeline with DecontX / SoupX, extraction, contamination calls, figures).

## Figures

| Figure | Script |
|---|---|
| Fig 1 | `code/05_figures.R` (ARM = decontx) |
| Fig 2 | `code_GSE136831/05_figures.R` (ARM = decontx) |
| Supp Fig 1 | `code/05_figures.R` (ARM = soupx) |
| Supp Fig 2, 3 | `code/05b_supp_figures.R` |
| Supp Fig 4 | `code_LPS/05_figures.R` |
| Supp Fig 5 | `code/20_suppfig5_gsea.R` |
| Supp Fig 6 | `code_GSE136831/05c_suppfig4.R` |
| Supp Fig 7 | `code_GSE136831/05_figures.R` (ARM = soupx) |
| Supp Fig 8, 9 | `code_GSE136831/05b_supp_figures.R` |

To rerun everything: `bash rerun_doublets_heavy.sh` (Seurat objects), then `bash rerun_doublets_light.sh` (caches, figures, A4 set). `render_A4.sh` renders the A4 versions. Shared plot styling lives in each folder's `figure_style.R`. Set `BASE_DIR` at the top of each script to your project path; data are downloaded from GEO (GSE280003, GSE136831) and are not stored in this repository.


