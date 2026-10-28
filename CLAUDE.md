# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project: GSE280003 — Bleomycin Pulmonary Fibrosis scRNA-seq

### Reference
- **Paper:** Gpnmb and Spp1 mark a conserved macrophage injury response masking
  fibrosis-specific programming in the lung (King et al., JCI Insight, 2024, PMID: 39509324)
- **Re-analysis for:** Meca-Laguna et al. (γδ T Cells Target Senescent Cells and Alleviate Pulmonary Fibrosis)
- **GEO:** GSE280003 — CD45+ sorted cells, bleomycin time course, mouse lung

### Current state (2026-10-24): scDblFinder rerun
The project lives on the Seagate drive: **`E:/solo-project-rna-contamination`** (every
script's `BASE_DIR`). Every dataset was rerun end to end with **scDblFinder doublet
removal** (`02a_doublets.R` in each code folder), because the methods claim doublet
removal and the nFeature cap alone missed most doublets. The pre-doublet results are
kept, untouched, in `_pre_doublets/` (data*, figures*, final-figures, all 8 objects).
**Numbers quoted further down this file are pre-doublet unless marked otherwise**;
`data_all/doublet_comparison.xlsx` has the before/after for every story gene.
- Doublets: mouse BLM 2,306 / 35,181 (6.6%), LPS 2,629 / 42,080 (6.2%), human
  1,726 / 26,923 (6.4%; 1,499 beyond the authors' Multiplets). In mouse most doublets
  were BELOW the old 5,000-gene cap. Calls are made once on uncorrected counts and
  saved (`doublets.rds`), so all arms drop identical cells, before ambient correction.
- The mouse SoupX arm is now **floor-free** (the old floored object is only in the
  snapshot); `SOUPX_CAVEAT` is NULL. SoupX now removes 5.2% of counts (DecontX 7.4%).
- **Findings that hold:** Spp1 is a false DEG in B and T cells at D07 and D14 (ambient
  rank 172; Gpnmb 1,858, out of the set); contamination genes still enrich Monocytes /
  Macrophages (padj 3e-27 / 1e-24); human CCL18 is still a false DEG in B, T and NK,
  SPP1 still not; LPS S100a8/S100a9 in B cells still false DEGs and Spp1 still has
  zero calls; Lung Fibrosis WP3632 is still significant in BLM (padj 0.044, was 0.019)
  and in LPS (0.002).
- **What changed:** Spp1 in **NK cells D14 is no longer a strict call** (after
  correction lfc 1.12, padj 0.039 - reduced, not abolished). Mouse calls rose to
  D07 240 / D14 467 (were 301 at D14). LPS lost S100a8 in T cells D06 and S100a9 in NK
  D06 (no longer significant before correction). Human TGF-beta WP366 is now
  significant (padj 0.017); human Lung Fibrosis still n.s. (0.064).
- New cross-dataset analyses in `code_all/` (see "Cross-dataset analyses" below).
- Figure folders: `final-figures/Figure 1/` ... `SupFig 8/`, each with `<name>_full.png`
  and every panel alone, PNG 600 dpi (`save_figure_folder()` in each figure_style.R).
- To rerun everything: `bash rerun_doublets_heavy.sh` (objects; ~3.5 h), then
  `bash rerun_doublets_light.sh` (caches, figures, A4 set, docx; ~25 min).
- A cancer dataset was considered and set aside (2026-10); it is not part of this project.

### Hypothesis
Pro-fibrotic macrophage RNA (e.g. Spp1, Gpnmb) contaminates other cell types as ambient RNA.
Goal: show Spp1 is a false DEG before ambient-RNA correction, and disappears after.

**Primary dataset: GSE280003 (mouse).** A human IPF validation on a 3 + 3 subset of
**GSE136831** was added 2026-09-13 in its own folders — see
[Secondary dataset](#secondary-dataset-gse136831--human-ipf-lung). The earlier human IPF
(GSE128033) and liver-fibrosis (GSE136103) datasets were removed — see
[Removed datasets](#removed-datasets) for re-download recipes.

## Environment
- **OS:** Windows 11, x86_64, **6.3 GB RAM** — tighter than the 8 GB Posit Cloud target.
  Only one Seurat object fits in memory at a time (each is ~3.4 GB once loaded).
- **R:** 4.4.0 (ucrt, "Puppy Cup")
- **Key packages:** Seurat **v5** (5.4.0), harmony, celda (DecontX), SoupX, SingleR,
  celldex, biomaRt, presto, patchwork, ggrepel, writexl

### Seurat load gotcha (bites every script)
Always call `library(Seurat)` explicitly at the top. Seurat 5.4.0 was built under
R 4.4.3 while this machine runs 4.4.0, so lazy S4 auto-loading — calling e.g.
`DefaultAssay()` on an object you only `readRDS()`-ed — dies with
`Unable to load module "AnnoyAngular"`. An explicit `library(Seurat)` works fine.

## Directory Structure
```
E:/solo-project-rna-contamination/      (Seagate drive since 2026-10-24)
├── code/              # GSE280003 mouse scripts (00_ … 09_)
├── code_all/          # cross-dataset analyses, all three datasets (datasets.R = config)
├── data_all/          # tables from code_all/ (xlsx + rds)
├── figures_all/       # figures from code_all/ (PNG 600 dpi + PDF, panels separate)
├── final-figures/     # A4 set, All_figures_A4.docx, and one folder per figure
├── _pre_doublets/     # snapshot of every result before the scDblFinder rerun
├── data/              # mouse processed outputs, raw_counts/, cache/
├── figures/           # mouse figures (PDF + PNG, 300 dpi)
├── code_GSE136831/    # human IPF scripts (01_ … 06_), deliberately separate
├── data_GSE136831/    # human outputs, raw/ (zUMIs files), cache/
├── figures_GSE136831/ # human figures
├── code_LPS/          # mouse LPS arm of GSE280003 (01_ … 05b_), non-fibrotic control
├── data_LPS/          # LPS outputs, raw_counts/, cache/
├── figures_LPS/       # LPS figures (Supp Fig 4 only)
├── logs/              # Rscript run logs
├── manuscripts/       # draft manuscript text (ambient_rna_perspective.md)
└── docs/superpowers/  # skill docs — do not edit unless asked
```
The γδ T cell / senescence side project lives in `../senolytic_gamma_delta/` and is a
separate project. No γδ-specific analysis belongs here.

## Pipeline
Scripts are numbered and **must be run in order**. Each reads the previous step's output from `data/`.

| Script                    | Purpose                                                                                   |
|---------------------------|-------------------------------------------------------------------------------------------|
| `00_install_packages.R`   | Install CRAN + Bioconductor deps. Run **once**.                                            |
| `01_download_GEO_data.R`  | Pull the 9 filtered count matrices from GEO into `data/raw_counts/`.                        |
| `02a_doublets.R`          | scDblFinder once per sample on uncorrected counts → `data/doublets.rds`. Run before 02 (also in `code_LPS/`, `code_GSE136831/`). |
| `02_pipeline.R`           | QC → ambient correction → SCTransform v2 → Harmony → UMAP → SingleR. **Set `CORRECTION`** to `"none"`, `"decontx"` or `"soupx"` at the top and run once per arm. |
| `03_extract.R`            | Heavy pass, one arm at a time: per-gene counts, per-cell-type DEGs, cached cell-level frame → `data/cache/`. **Set `ARM`.** Run for all three arms. |
| `03b_ambient_profile.R`   | Per-gene removed counts, on barcodes shared by the two arms → `ambient_profile_<ARM>.rds`. **Set `ARM`.** |
| `04_contamination.R`      | Contamination gene sets and the three Excel workbooks.                                      |
| `04b_pathways.R`          | Enrichment of contamination genes (PanglaoDB + WikiPathways) → `pathways_<ARM>.rds/.xlsx`. **Set `ARM`.** |
| `05_figures.R`            | Fig 1 (`ARM=decontx`) or Supp Fig 1 (`ARM=soupx`) + volcano folders, from the cache. **Set `ARM`.** |
| `05b_supp_figures.R`      | Supp Figs 2-3: dot plots, violin, per-arm Spp1 UMAPs. Reads all three arms; no `ARM`. |
| `06_soupx_rho.R`          | Floor-free SoupX contamination per sample from `raw_counts/` → `SuppFig_SoupX_contamination`. Independent of 02–05. |
| `07_gsea.R`               | Unbiased GO BP GSEA on B / T / NK at D14, both arms → `gsea_D14.rds/.xlsx` + `figures/gsea/GSEA_barplot_*`. Reads the 03 caches only. |
| `07b_gseaplots.R`         | `gseaplot2` panels for the GO IDs in its `TERMS` list, uncorrected vs DecontX, ambient genes red on the tick rail. |
| `09_figures_docx.R`       | All eleven A4 figures into one Word document, one per A4 page -> `final-figures/All_figures_A4.docx`. Independent of 01-07. |
| `10_spp1_macrophage_replicates.R` | Spp1 fold change in macrophages per mouse (bars = mean ± SEM, dots = mice), uncorrected / DecontX / SoupX; Welch t on log2 per-sample means → `figures/Spp1_macrophage_FC`. D14 ~17x uncorrected (p = 0.003), ~14x DecontX, ~18x SoupX - a real macrophage induction that survives correction. |
| `11_tcell_gsea_change.R`  | T-cell GO BP terms that change most with DecontX (from 07's GSEA, D14): only terms significant BEFORE correction (527; 11 still significant after), top 20 by NES change, leading-edge redundancy filtered; bar = NES, red shade = padj for significant bars only, grey = n.s. (Biel: a diverging padj scale was confusing); ONE panel, two dodged bars per term (upper = uncorrected, lower = DecontX) with an arm key "red = Uncorrected, grey = RNA-corrected" - valid only while no corrected bar is significant; the script rewords the key if one is → `figures/gsea/GSEA_Tcells_change_D14`. All top 20 are myeloid programs flipping from positive to negative, non-significant NES (myeloid leukocyte migration, chemotaxis, macrophage migration, phagocytosis, MHC-II antigen presentation). |
| `13_gsea_inflammatory_overlay.R` | One gseaplot2-style figure with BOTH arms overlaid (running ES red/blue + NES/p/padj box, one tick rail per arm, both ranked metrics) for `TERM` in `CELL_TYPE`; built from `enrichplot:::gsInfo` because gseaplot2 cannot overlay two runs → `figures/gsea/GSEA_overlay_<type>_<GO>`. Also writes `GSEA_sidebyside_<type>_<GO>` with real gseaplot2 columns (shared RES axis), and asserts the overlay curves equal gseaplot2's exactly and peak at the reported ES (diff 0). Default T cells GO:0050729 positive regulation of inflammatory response: NES 1.47, p 0.0032, padj 0.029 uncorrected → NES -1.64, p 0.00083, padj 0.13 DecontX. |
| `18_composition_arms.R`   | Alluvial composition for the DecontX and the SoupX arm side by side (for merging Fig 1 with Supp Fig 1), via `composition()` / `alluvial_plot()` now shared in `code_all/datasets.R` → `figures/Composition_DecontX_SoupX`. **The arms are NOT identical**: correction moves counts, not cells, but each arm is clustered and SingleR-labelled on its own, so borderline clusters change label - D14 monocytes 28% (DecontX) vs 38% (SoupX), DC and NKT smaller in SoupX. Do not reuse one plot for both. The legend comes from an invisible all-levels layer so plots missing a cell type still share one legend. |
| `19_volcano_methods.R`    | One cell type, Uncorrected / DecontX / SoupX volcanoes in a row (Fig 1 panel style, B/T/NK labels); gold = calls made by BOTH methods → `figures/volcanoes_extra/Volcano_methods_<type>_<tp>`. T cells D14: calls DecontX 175, SoupX 38, both 32 (Spp1 in both); up-DEGs 785 → 424 (DecontX) vs 876 (SoupX) - SoupX removes less soup (5.2% of counts vs 7.4%) and labels cells differently, so its DEG count is not lower. |
| `17_umap_by_timepoint.R`  | Cell-type UMAP split into Control / Day 7 / Day 14 (DecontX arm, as Fig 1 A), one shared embedding and identical axis limits, each panel in a black box, CT_COLOURS; legend keys are filled circles with a black outline (drawn from the FILL scale with shape 21 - from the colour scale the keys come out empty) → `figures/UMAP_celltype_by_timepoint` + one PNG per timepoint. Also the 3 x 3 grid (rows Uncorrected / DecontX / SoupX, columns Control / D7 / D14; theme_bw boxes, grey strips) → `figures/UMAP_celltype_grid_arms`; each arm has its own UMAP, so rows share no coordinates. Standalone; Fig 1 A is unchanged. |
| `16_gsea_up_counts.R`     | **The headline finding (Biel, 2026-10-24).** Number of GO BP terms significantly UP (padj < 0.05, NES > 0) in the D14 GSEA, uncorrected vs DecontX, two figures, three panels each (T, B, NK; own y axis per panel; x = Uncorrected / Corrected; red / grey; no title or subtitle, as Biel asked for assembly) → `figures/gsea/GSEA_up_counts_D14`, `GSEA_down_counts_D14`, `data/gsea_counts_D14.csv`. Counted over every term in each arm's full gseaResult. **UP: T cells 530 → 0**, B 117 → 0, NK 19 → 3. DOWN: T 25 → 15, B 14 → 10, NK 14 → 8. (530 vs the 527 in 11: 11 only counts terms tested in both arms.) |
| `15_gsea_kept_terms.R`    | GO BP terms significant BOTH before and after DecontX, B / T / NK (D14), near-identical terms collapsed (leading-edge Jaccard > 0.8, merges printed) → `figures/gsea/GSEA_kept_terms_D14`. **No term is significantly UP after DecontX in B or T cells - not even a new one.** Every survivor there is DOWN: ribosomal translation (leading edge 41/41 ambient - abundant everywhere, not myeloid) and mitochondrial ATP synthesis / electron transport. NK cells keep 2 UP (humoral immune response via immunoglobulin, IL-10 production; 3/8 and 2/19 ambient). Caveat when writing: "no surviving GSEA up-term" is not "no T-cell response" - 424 up-DEGs survive in T cells D14 (08 / 03_deg_pathways). |
| `14_volcano_celltype.R`   | Fig 1-style before/after volcano pair for any cell type (`CELL_TYPE`, `TP` env vars; default Fibroblasts D14) with the B/T/NK label set, gold = that type's strict calls → `figures/volcanoes_extra/` (pair PNG 600 dpi + PDF, each volcano alone). Fibroblasts D14: 98 cells, 67 up / 84 down → DecontX 84 / 84; only 6 calls (S100a4, S100a8, Spp1, Atrx, Itgal, Basp1). The volcano panel itself is `code/volcano.R`, shared with 05_figures.R. |
| `12_spp1_dotplot.R`       | Spp1 dot plot, every cell type x condition, Uncorrected vs DecontX; size = % expressing, fill = mean SCT expression on one shared grey→red scale; groups < 20 cells blank → `figures/Spp1_dotplot`. D14: T cells 53% → 6.5% expressing, B 46% → 4%, NK 61% → 19%, macrophages 82% → 60% (mean 2.3 → 1.7). Now three panels (Uncorrected / DecontX / SoupX); colour scale fixed at 0-1.5, values above squished, legend top "≥1.5" (Biel, 2026-10-25) - macrophages D14 are max red in every arm (2.31 / 1.73 / 2.21). SoupX D14 T cells 1.9% expressing (DecontX 6.5%). |

All of `03`–`05` accept an `ARM` environment variable that overrides the value at
the top of the file, so the arms can be batch-run without editing anything:
`ARM=soupx Rscript code/05_figures.R`.

### Why the ambient profile needs its own script
The obvious shortcut — subtract whole-object per-gene totals, uncorrected minus
corrected — is wrong here. Each arm was QC-filtered independently, so the objects
share only 96–98% of barcodes, and the SoupX object actually kept *more* cells than
the baseline (34,281 vs 32,990). Subtracting whole-object totals then measures the
difference in cell composition as much as the correction; for SoupX it floors most
genes at zero and inverts the ranking into noise (Cd74 fell to rank 17,570).
Restricted to shared barcodes it is exactly the counts the method removed, and the
two methods then agree closely (Spp1 rank 191 vs 197, Lyz2 9 vs 9). Normalising to
library share instead does not fix it — that measures loss of share, not removal.

`02_pipeline.R` replaces the old `02_pipeline_no_soupx.R`, `03_pipeline_with_decontx.R`
and `03_pipeline_with_soupx.R`, which were ~90% duplicate code. `03_`–`05_` replace the
old 75 KB `04_comparison_plots.R` and the two `05_` scripts.

### Running a script
```r
# from an R session at the project root
source("code/03_extract.R")
```
There are no tests, no build step, no lint config. The "build" is running scripts top-to-bottom.

GEO provides **filtered matrices only** — no raw droplet matrix. See the ambient
correction section below for what that means for each method.

## Samples
| GSM        | Condition | Timepoint | Replicate |
|------------|-----------|-----------|-----------|
| GSM8585421 | Control   | D00       | 1         |
| GSM8585422 | Control   | D00       | 2         |
| GSM8585423 | Control   | D00       | 3         |
| GSM8585479 | Bleomycin | D07       | 1         |
| GSM8585480 | Bleomycin | D07       | 2         |
| GSM8585481 | Bleomycin | D07       | 3         |
| GSM8585490 | Bleomycin | D14       | 1         |
| GSM8585491 | Bleomycin | D14       | 2         |
| GSM8585492 | Bleomycin | D14       | 3         |

Processed objects carry `condition` = `Control` / `Day7_BLM` / `Day14_BLM` and
`timepoint` = `D00` / `D07` / `D14`. 32,386 cells survive QC; SingleR resolves 11 cell
types (B cells, T cells, NKT, NK cells, Monocytes, Macrophages, DC, Neutrophils,
Basophils, Endothelial cells, Fibroblasts).

## Architecture & Conventions

### Ambient correction: DecontX is primary, SoupX is orthogonal validation
- **DecontX** (celda) is the primary path. It estimates a per-cell contamination
  fraction (`decontx_theta`) with no user-set parameters and needs no raw droplet
  matrix, which suits a GEO series that ships filtered matrices only.
- **SoupX** runs with `tod == toc` (no empty droplets), estimating the soup profile
  from within-cluster variation. Usable as an orthogonal check, but weaker here.
- **Never re-introduce the per-timepoint `min_rho` floors** that the old SoupX script
  applied (D00 = 0.15, D07 = 0.25, D14 = 0.35, enforced *after* estimation). They
  hard-code the study's own conclusion — that contamination rises with fibrosis — into
  the input, making the result circular. `02_pipeline.R` accepts whatever `autoEstCont`
  returns. Since the 2026-10-24 rerun `data/seurat_with_soupx.rds` is floor-free; the
  floored run survives only in `_pre_doublets/`.
- **Measured consequence of the floors** (`06_soupx_rho.R`, `data/soupx_rho_floorfree.csv`):
  6 of the 9 saved rho values sat exactly on a floor. Re-estimated floor-free, every
  sample is 3–16% and there is **no rise with bleomycin** — means D00 8.5%, D07 5.0%,
  D14 4.8% (SD shown on the figure). The saved values were 2–11× higher. Even the three
  saved values that were *not* floors fail to reproduce (0.32 → 0.16, 0.41 → 0.06,
  0.50 → 0.05), so filtered-only SoupX rho is sensitive to marker selection — treat any
  single value with caution. Never claim a contamination trend across timepoints from
  the saved SoupX object.

### Memory strategy (critical — 6.3 GB ceiling)
- **Never hold two Seurat objects in memory at once.** `03_extract.R` loads one arm,
  writes small cached RDS files to `data/cache/`, frees, and exits; `04_` and `05_` then
  work only on those caches. This is why the heavy pass is separate from plotting.
- **Never hold all samples in memory at once** in `02_pipeline.R`: process one sample,
  save, free, reload for merge.
- Call `gc()` after removing large objects.
- **Hard ceiling: 100,000 cells.** SCTransform crashes above this. This dataset is 32k.
- SCTransform is always called with `vst.flavor = "v2"`, `method = "glmGamPoi"`,
  `ncells = 5000`, `conserve.memory = TRUE`.

### Seurat v5 gotchas baked into these scripts
- Gene symbols are resolved (via biomaRt or `features.tsv.gz` col 2) **before** creating
  the Seurat object — renaming after the fact on Assay5 layers is error-prone.
- `SCTransform(vst.flavor = "v2")` handles split layers natively.
- `RunHarmony()` no longer takes `assay.use=`.
- `PrepSCTFindMarkers()` must be called before any `FindMarkers()` on an SCT-integrated object.
- The RNA assay stays **split into one `counts.<sample_id>` layer per sample**. To get
  per-gene totals, `rowSums()` each layer and add — `JoinLayers()` copies the whole
  matrix and can blow the RAM ceiling.

### Performance
- **`presto`** (CRAN) is auto-detected by Seurat v5 in `FindMarkers` and gives a 10–100×
  speedup. Always install it.
- **Do not set `plan(multisession)`** before calling `PrepSCTFindMarkers` or
  `FindMarkers` — `PrepSCTFindMarkers` calls `future` internally and an outer
  multisession plan triggers nested-future / `FutureLaunchError`. Seurat would also
  serialise the full object per worker, making it slower not faster. Reset with
  `plan(sequential)` defensively.
- **No GPU acceleration.** AMD Radeon GPUs have no R bindings on Windows (no ROCm/OpenCL
  for Seurat or SingleR).

### Annotation & contamination — keep it unbiased
- Cell types: **SingleR + celldex** (`ImmGenData()`). No hard-coded marker gene lists for
  annotation. Canonical markers appear only in the supplementary dot plot, whose entire
  job is to let a reviewer check the SingleR calls.
- Contamination genes are derived **from the data**, never hard-coded. A gene counts as
  contamination in a cell type at a timepoint when it is (a) significantly UP vs Control
  before correction, (b) non-significant after, and (c) in the ambient set — the genes
  covering the top 80% of the removed counts. Spp1/Gpnmb must fall out of that ranking
  on their own; that is the whole point of the analysis.
- **What that ranking actually returned** (DecontX, shared barcodes): Spp1 rank 191,
  Ccl6 140, Fabp5 370, Apoe 54, Cd74 10, Lyz2 9 — all in the ambient set. **Gpnmb is
  rank 2,697 and is NOT in it.** Gpnmb also fails the DE criterion independently: it
  was never significant in B / T / NK cells before correction (padj 0.73 / 1.0 / 1.0).
  Ccl6 likewise fails the DE criterion (padj 1.0 before in all three). Only Spp1 (all
  three lineages) and Fabp5 (B and T) behave as the manuscript describes. Do not
  restate the draft's "Spp1, Gpnmb, Ccl6 and Fabp5" claim without re-checking it.
- **No γδ T cell-specific analysis here.** That work lives in `../senolytic_gamma_delta/`
  and is a separate project.

### GSEA: ambient RNA poisons the pathway result, not just the DEG list
Added 2026-09-22 (`07_gsea.R`, `07b_gseaplots.R`). GO BP GSEA on the **full ranked
gene list** (`avg_log2FC`, D14 vs Control, ~10.3–11.1k genes — `logfc.threshold`
was 0 in `03_extract.R`, so nothing is truncated), B / T / NK, both arms,
`pvalueCutoff = 1` so a term can be compared before and after correction.
- **Genes are marked with the ambient set (1,714 genes), not the strict
  contamination calls.** GSEA is rank-based, so a soup transcript only has to sit
  high in the ranking to move a term — it does not have to pass the DEG cutoffs.
- **Spp1 is rank 1 of 10,860 in the uncorrected T-cell ranking and rank 3 of
  10,331 in B cells** (NK rank 67). C1qa is 31st in B cells.
- **Significant terms before → after DecontX: B 115 → 17 kept / 98 lost,
  T 222 → 14 / 208, NK 20 → 9 / 11.**
- **The B-cell prediction holds.** Uncorrected B cells return myeloid leukocyte
  migration (NES 1.85, padj 7.8e-5; 23/42 leading-edge genes ambient), monocyte
  chemotaxis (9/12), granulocyte/neutrophil chemotaxis, myeloid leukocyte
  activation, inflammatory response (66/148) — every one lost after correction.
  T cells add **macrophage activation** (NES 1.76, padj 0.0045 → padj 0.86) and
  myeloid cell differentiation (49/111). Leading edges are Spp1, C1qa, Csf1r,
  Cx3cr1, Itgam, Ccl4, S100a8/9, Il1b, Aif1, Fcer1g.
- **NK cells are the weak case:** only 20 significant terms, and the sole myeloid
  one is complement activation (4/9 leading-edge ambient, C1qa/b/c + Il1b).
- **Caveat — do not lead with the top of the ambient ranking.** The highest
  ambient leading-edge shares belong to *down*-regulated ribosomal terms
  ("translation at (pre/post)synapse", "cytoplasmic translation"; 91–100% ambient),
  which mostly survive correction. Those are soup housekeeping, the same genes
  `04b_pathways.R` strips from its ORA query — they cannot be dropped from a GSEA
  ranking without breaking the statistic, so they are excluded from the figures by
  hand instead. The claim is about the myeloid *program* terms.
- Figures are unnumbered extras in `figures/gsea/`; term picks live in `TERMS` at
  the top of `07b_gseaplots.R`. The script strips gseaplot2's blue/red rank band
  from the tick rail so its red cannot be confused with the ambient ticks.

### DEG convention
Fixed across every figure and table: **|log2FC| > 0.58, padj < 0.05** (Wilcoxon via
presto on the SCT assay, Bonferroni-adjusted as Seurat reports it). Volcanoes have **no
subtitles**: the thresholds appear as dashed lines and in the figure caption. Cell types
with fewer than 30 cells in either group of a contrast are skipped.

### File output
- Save every figure as **both PDF and PNG at 300 dpi**.
- **A4 portrait set (added 2026-10-03).** `A4=1` in the environment makes any 05 script
  write its numbered figure to `final-figures/` as `<name>_A4.pdf` / `.png` on an exact
  A4 portrait page — 8.27 x 11.69 in = 595 x 841 pt = 2481 x 3507 px at 300 dpi:
  `A4=1 ARM=decontx Rscript code/05_figures.R`. The default 15 x 15.5 in canvas is
  untouched and still writes `figures*/`. Biel's problem that this solves: a 15-in-wide
  PNG is scaled to ~42% when inserted in Word, and a 15 x 15.5 in PDF page is scaled to
  ~53% by "fit to page" when printed on A4, so the 9 pt text landed at 4-5 pt.
  - **It is a re-layout, not a smaller `ggsave()`.** 15 x 15.5 is aspect 0.97 and A4
    portrait is 0.71, so the panel grid cannot be rescaled into the page without
    distortion. In A4 mode each volcano pair takes its own full-width row — five rows
    (A/B, C, D, E, F), heights `c(2.35, 1.6, 1.6, 1.6, 3.7)`. Panel F needs that much
    height or the term names written inside the enrichment bars overlap; that was the
    one thing that broke on the first attempt. The LPS figure keeps four rows, because
    its panel E is a single UMAP and still fits beside F.
  - **Text sizes had to change with it.** ggplot sizes are absolute points, so halving
    the canvas alone leaves 10 pt text on panels of half the width and the labels
    collide. `SZ` in each `figure_style.R` holds both columns, A4 and default, and every
    size in 05/05b/05c now reads from it. **Do not edit the non-A4 column** — those are
    the numbers the approved `figures*/` outputs were drawn with.
  - **Point layers are rasterised in A4 mode** (`rast()`, ggrastr, 450 dpi); text, axes
    and lines stay vector. ~300k vector circles, not the page size, is what made the old
    PDFs 5-8 MB and slow to open. The A4 PDFs are 0.13-1.9 MB.
  - **Supp Figs 3 and 8 are A4 width x their own height** (8.27 x 3.2 in) rather than a
    padded full page: they are a single row of three UMAPs, and a full page would be 70%
    blank. Printing them on A4 with fit-to-page leaves them at 1:1.
  - **Word caveat.** A4 with 2.54 cm margins leaves only 6.27 in of text width, so Word
    still scales a full-width figure to 76% on insert. Set the margins to ~1-1.5 cm on
    the figure pages, or accept 76% (7.5 pt text renders at ~5.7 pt).
  - A4 mode writes the numbered figures only. The unnumbered extras
    (`SuppFig_Enrichment_scores*`) and the per-pair volcano folders sit behind
    `if (!A4)` and keep their own deliberately wide canvases.
- **One Word document with every A4 figure** (`code/09_figures_docx.R`, added 2026-10-03)
  → `final-figures/All_figures_A4.docx`, one figure per A4 page, 11 pages.
  Order is the manuscript convention — **Figure 1, Figure 2, then Supplementary
  Figures 1-9** — set by `FIGURES` at the top of the script; change that vector to
  reorder (e.g. to the narrative order of the numbering table above, which interleaves
  the human set after Supp Fig 4).
  - The page is A4 (11906 x 16838 twips) with **0.5 cm margins**, and each figure is
    placed at 19.8 cm wide. That is the point of the file: Word scales an inserted image
    down to the text width, so the default 2.54 cm margins are what shrank the figures.
    At 0.5 cm the full-page figures sit at ~94% of their true size instead of 76%.
  - Images are placed with `w:pageBreakBefore` on each paragraph after the first, not
    with an empty page-break paragraph, which would add a line of height and push a
    28.0 cm figure onto a second page (usable text height is 28.7 cm).
  - Built as **raw OOXML** (a .docx is a zip of XML parts, assembled with `zip` +
    `png`). `officer`, `pandoc` and Python are all absent on this machine, and both
    officer and pandoc would need a reference .docx to control the page setup anyway.
  - Rebuild it after re-rendering the figures: `Rscript code/09_figures_docx.R`.
- **Figure numbering (renumbered by Biel, 2026-10-25) — mouse first, then human:**

  | Figure | File | Content | Script |
  |---|---|---|---|
  | Fig 1 | `figures/Fig1` | mouse, DecontX | `code/05_figures.R` (`ARM=decontx`) |
  | Supp Fig 1 | `figures/SuppFig1` | mouse, SoupX, same layout | `code/05_figures.R` (`ARM=soupx`) |
  | Supp Fig 2 | `figures/SuppFig2` | A/B marker dot plots DecontX/SoupX, C Spp1 violin uncorrected vs **SoupX** | `code/05b_supp_figures.R` |
  | Supp Fig 3 | `figures/SuppFig3` | Spp1 UMAPs, uncorrected / DecontX / SoupX (one row) | `code/05b_supp_figures.R` |
  | Supp Fig 4 | `figures_LPS/SuppFig4` | mouse LPS: UMAPs, volcanoes, corrected S100a8 UMAP, enrichment. **The whole LPS story is this one figure** | `code_LPS/05_figures.R` |
  | **Supp Fig 5** | `figures/SuppFig5` | **NEW (2026-10-25).** Pathway-level artefact, mouse BLM D14 GSEA: A significantly UP GO pathways T / B / NK uncorrected vs corrected (530→0, 117→0, 19→3); B T-cell positive regulation of inflammatory response, two gseaplot2 columns side by side, uncorrected | DecontX (NES 1.47 padj 0.029 → NES -1.64 padj 0.13; Biel chose side-by-side over the overlay, 2026-10-25 - `PANEL_B=overlay` restores it); C significantly DOWN pathways (25→15, 14→10, 14→8) | `code/20_suppfig5_gsea.R` (reuses the plot objects of `16_gsea_up_counts.R` and `13_gsea_inflammatory_overlay.R`) |
  | Fig 2 | `figures_GSE136831/Fig2` | human, DecontX | `code_GSE136831/05_figures.R` |
  | Supp Fig 6 | `figures_GSE136831/SuppFig6` | human IPF Cell Atlas panel | `code_GSE136831/05c_suppfig4.R` |
  | Supp Fig 7 | `figures_GSE136831/SuppFig7` | human, SoupX | `code_GSE136831/05_figures.R` (`ARM=soupx`) |
  | Supp Fig 8 | `figures_GSE136831/SuppFig8` | as Supp Fig 2, CCL18 violin | `code_GSE136831/05b_supp_figures.R` |
  | Supp Fig 9 | `figures_GSE136831/SuppFig9` | as Supp Fig 3, CCL18 | `code_GSE136831/05b_supp_figures.R` |

  2026-10-25: the new GSEA figure took **Supp Fig 5**, and the human supplementary set
  shifted down one (5→6, 6→7, 7→8, 8→9). Only numbers and bottom labels changed — no
  figure content was touched. The superseded outputs are in
  `figures_GSE136831/_superseded/renumber_2026-10-25/` and
  `final-figures/_superseded_renumber_2026-10-25/` (incl. the old `SupFig 5-8` folders).
  The numbers are set by constants, not file names: `FIG_NAMES` / `SUPP_QC` /
  `SUPP_UMAP` in `code_GSE136831/figure_style.R` and `SUPP_ATLAS` in
  `05c_suppfig4.R` (still named after its 2026-10-02 number). The cut LPS QC
  figures moved to `FIG_QC = "SuppFig10"`, `FIG_DOTS = "SuppFig11"` so they cannot
  collide with Supp Fig 9; they are not in the paper.
  Earlier (2026-10-02): the LPS figure moved from Supp Fig 8 to Supp Fig 4; those
  superseded files are in `figures_GSE136831/_superseded/SuppFig4.*` and
  `figures_LPS/_superseded/SuppFig8.*`.
  `final-figures/` also keeps a default-canvas copy of every numbered figure
  (`<name>.png/.pdf`), refreshed from `figures*/` on 2026-10-25 - re-copy after re-rendering.

  Numbers and shared style (palettes, `theme_umap`, `umap_plot`, `gene_umap`, `save_fig`)
  live in each folder's `figure_style.R`, sourced by `05` and `05b`. `05b` reads the
  cell caches of all three arms together (small data frames, fine for RAM). Unnumbered
  extras: `SuppFig_Enrichment_scores*`, `SuppFig_SoupX_contamination`,
  `SuppFig_Ambient_Mouse_vs_Human`, `SuppFig_EmptyDroplets`, the volcano folders.
  Outputs from the older layout are in `figures*/_superseded/`.
- **Bottom-of-figure caption = the figure number only**, bold black ("Figure 1",
  "Supplementary Figure 3"), from `fig_label()`. The method details that used to sit
  there (correction arm, thresholds, SoupX rho-floor caveat, dataset line) belong in the
  manuscript legend — on the page they were an unreadable grey strip. The caveat itself
  is still true and still recorded here; per-file volcano captions keep their text.
- **Supp Figs 3/7 are one row: the focus gene per arm** (uncorrected, DecontX, SoupX),
  grey at zero to dark red, one shared colour scale. A cell-type row above it was tried
  twice — first the full palette, then a macrophages-and-monocytes highlight — and both
  were dropped as confusing: the cell-type map belongs in Fig 1/2 only.
- **Supp Figs 2/6 panel C uses SoupX, not DecontX**, as the corrected state: DecontX also
  strips the focus gene from the macrophages that genuinely express it (the same
  over-correction that zeroes 20 human macrophages), so SoupX shows the per-cell-type
  effect more fairly. Cell types called in only one arm (mouse ILC, Epithelial cells)
  therefore appear as a single violin.
- Main-figure style, as specified by Biel: centred bold title "Ambient RNA contamination
  in mouse datasets" / "... human datasets" (" (SoupX)" appended on Supp Figs 1 and 5); every
  panel title centred; A/B UMAPs untitled, boxed (no x/y axis lines), legend underneath;
  condition colours green (Control) / blue (Day 7) / red (Day 14 or IPF), with the mouse
  legend reading "Control" / "Day 7 - BLM" / "Day 14 - BLM". Cell types everywhere
  (main and supplementary UMAPs) use the fixed, hand-picked `CT_COLOURS`
  (Trubetskoy's distinct colours, one hue family per type, same colour for a lineage in
  mouse and human) — not ggplot's default hue wheel, whose neighbouring blues/greens
  were indistinguishable. Volcano panel titles are
  `"<cell type> - Uncorrected"` / `"<cell type> - Corrected"`, Up/Down/NS colours
  unchanged, gold = contamination genes. A gene undetectable after correction is simply
  not labelled on that side.
- **Volcano label sets** (`labels_for()` in `05_figures.R`):
  - mouse main C/D/E (B, T, NK): `Spp1, Apoe, Ctsb, Ctsd, Lyz2, C1qa, Fn1`; every other
    mouse cell type: `Spp1` only. Human main C/D/E: `CCL18` only.
  - `volcanoes_macrophage*/`: the PanglaoDB "Macrophages" contamination genes from
    `04b_pathways.R`, ordered by contamination importance (ambient rank) — mouse top 10
    (`Cd74, Ctss, Ptprc, Tyrobp, S100a4, Cybb, S100a8, Il1b, Lgals3, Mpeg1`) plus `Spp1`,
    which is not itself in that term; human all 9 (`CD74, HLA-DRA, TYROBP, FABP4,
    ALOX5AP, LST1, ADGRE5, FCGR3A, HPGD`) plus `CCL18`.
- **Panel F = enrichment of the contamination genes**, ranked by our padj: two closed boxes
  (PanglaoDB cell type, top 6; WikiPathways, top 10) sized to their bar counts, term names
  written inside the bars, no overlap counts, light blue = padj < 0.05, grey = n.s., no
  threshold line (it ran through the labels). The focus-gene UMAP that briefly sat in
  panel F now lives in Supp Figs 3/6.
- **Enrichment scoring.** `SuppFig_Enrichment_scores*` shows the same terms two ways
  side by side: our BH-adjusted hypergeometric p (background = all DE-tested genes) and Enrichr's
  **combined score** (ln(p) × z), fetched from the Enrichr API in `04b_pathways.R`.
  Enrichr scores against its own whole-library background, so its p-values differ from
  ours by design. Libraries (PanglaoDB_Augmented_2021 + species-matched WikiPathways_2024)
  are fixed before seeing results; mito/ribosomal genes are removed from the query.
  Top 6 cell types and top 10 pathways, non-significant bars greyed.
  Results: mouse — myeloid identity (Monocytes padj 6e-25, Macrophages 2e-18, Alveolar
  macrophages 1e-16) and pathways incl. phagocytosis, TYROBP, complement, TGF-β,
  **Lung Fibrosis WP3632 (padj 0.019; rank 9 by padj, 7th by combined score)**. Human
  DecontX — myeloid identity significant (DC, monocytes, macrophages, padj 1e-6–1e-8) but
  **no pathway reaches padj < 0.05** (best 0.066; Lung Fibrosis WP3624 padj 0.14; 93
  genes). Human SoupX (54 genes) is not significant even for cell type (Macrophages padj
  0.057). Do not describe the human enrichment as showing a fibrosis signature.
- **One volcano pair per file**, in `figures/volcanoes/` and `figures/volcanoes_macrophage/`
  (plus `_SoupX` mirrors), named `Volcano_<cell_type>_<timepoint>[_macrophage]`. A single
  composite of all 21 pairs was unreadable; do not reinstate one.
- Comments explain each step — Biel is building bioinformatics skills, so prefer clarity
  over terseness in script comments (this is the opposite of the default "no comments"
  rule and applies only to the R scripts in `code/`). Keep them to one useful line per
  step; the old banner-block style was too verbose.

## Secondary dataset: GSE136831 — human IPF lung

Adams et al., *Sci Adv* 2020. Whole-lung dissociation, 312,928 cells, Control / COPD /
IPF. COPD is ignored. Lives entirely in `code_GSE136831/`, `data_GSE136831/`,
`figures_GSE136831/`; the mouse code is not shared or modified for it (Biel's choice,
accepting some duplication of 03–05).

### The subset
A seed-fixed (2026) random draw of **3 Control + 3 IPF subjects**, restricted to subjects
with ≥ 2,000 atlas cells (so B/T/NK clear the 30-cell DEG minimum) and whose every library
file exists. Drawn: Control **388C, 218C, 003C**; IPF **040I, 145I, 158I** — 26,923 atlas
cells, 10 libraries, 1.4 GB. Under 50k, so the immune-only filter did not trigger
(it would apply *after* correction). 87% of all atlas cells are immune (69% myeloid) and
macrophages are ~66% of the drawn cells, so the soup is macrophage-heavy.

### Scripts
| Script | Purpose |
|---|---|
| `01_download.R` | Random draw, downloads only the drawn libraries + gene IDs + metadata |
| `02_pipeline.R` | `CORRECTION` none / decontx / soupx (env var override). Per-library correction, merge, SCT, Harmony by library, UMAP |
| `03_extract.R` | Heavy pass per arm → `cache/` (cells, IPF-vs-Control DEGs per cell type, markers) |
| `03b_ambient_profile.R` | Removed counts per gene (trivially exact: arms share identical cells) |
| `04_contamination.R` | Contamination set + artefact burden → `contamination_IPF.xlsx` |
| `05_figures.R` | Fig 2 (`ARM=decontx`) or Supp Fig 6 (`ARM=soupx`), Control vs IPF |
| `05b_supp_figures.R` | Supp Figs 7-8, CCL18 as focus gene |
| `06_compare_species.R` | Mouse D14 vs human IPF: ambient-profile correlation, overlap tests, gene table, scatter figure |

### How it differs from the mouse pipeline — and why
- **Correction mode matches mouse: DecontX with no background, SoupX with
  `tod == toc`.** Empty droplets were tried and rejected, for measured reasons — do not
  reintroduce a background without re-reading this:
  - GEO also ships one zUMIs `dgecounts.rds.gz` per library keeping the top 10,000
    barcodes, which *looked* like it offered real empties. But the large IPF libraries
    exhaust that cap. Non-cell barcodes under 300 UMI: 5,131–8,108 in five of the six
    control libraries (003C: 3,621), versus **5 (145I-a), 33 (040I-b), 661 (158I-b)**
    in IPF. 145I-a's file holds only 6,000 barcodes in total.
  - A "< 100 UMI" rule therefore gives IPF soups a handful of droplets and control soups
    thousands. A fixed-count rule (2,000 lowest-UMI non-cells) was also run and was
    worse: in 145I-a it swept in barcodes up to 42,216 UMI, i.e. intact cells.
  - The only non-cell barcodes those IPF libraries have are 300–1,000-UMI debris, and
    debris profiles correlate with **cells** (Spearman 0.84–0.94), not with true empties
    (0.58–0.70). As background it would strip genuine cellular expression, only in IPF.
  - The authors called cells at ≥ 1,000 UMI (every atlas cell has 1,000–1,006 minimum).
- **Direct evidence from the true empties that do exist** (a descriptive result, not used
  for correction): SPP1, APOE, C1QB and CD74 are measurably present in genuine < 100-UMI
  droplets of control libraries and of IPF library 040I, where empty-droplet SPP1
  (5.8 per 10k UMI) equals its level in that library's cells (5.9). `06_compare_species.R`
  reports this.
- **Correction per library**, not per subject: one 10x channel is one soup.
- **QC once, before correction** (nFeature 200–6,000, `^MT-` < 20%), on uncorrected
  counts, so all three arms contain identical cells (26,343 after QC and multiplet
  removal) — except **20 macrophages** that DecontX reduces to zero counts (18 in 003C,
  one each in 145I-a and 158I-b; theta ≈ 1). Zero-count cells break SCTransform
  (`log_umi` is -Inf), so `02_pipeline.R` drops them after correction and logs them in
  `qc_log_<arm>.rds`. That DecontX fully absorbs some cells of the *source* lineage is
  the same theta interpretation trap seen in mouse. `03b` restricts to shared barcodes,
  so the ambient profile stays exact.
- **Cell types are the authors' published labels** (`Manuscript_Identity`, collapsed to
  lineages in `02_pipeline.R`), a deliberate exception to the SingleR rule: they are
  lung-specific, and identical across arms. Alveolar and interstitial macrophages are
  kept apart because the SPP1-high population sits in the latter. The authors'
  `Multiplet` cells are dropped. The dot-plot markers deliberately exclude
  contamination genes (SPP1, APOE, C1Q*), so the label check cannot be circular.
- **`umicount$inex$all` (intron + exon)**: the matrix that reproduces the published
  atlas exactly (166/166 cells matched on nUMI; exon-only gave ratio 0.55).
- One contrast, **IPF vs Control**, so one Excel workbook, no D07/D14/shared analogue.

### Results (DecontX unless noted; 2026-09-13)
- **The soup is conserved across species.** Ambient fractions correlate at Spearman 0.71
  (0.70 without housekeeping genes); the two 80% ambient sets share 867 genes vs 178.5
  expected (4.9-fold, p ≈ 0). DecontX and SoupX return nearly the same human top 25
  (FTL, MALAT1, TMSB4X, MT-*, B2M, CD74, APOC1, HLA-DRA). Removed: DecontX 10.2% of
  counts, SoupX 4.1% (SoupX rho per library 2.5–7.6%).
- **The artefact-burden gradient replicates.** Share of each lineage's IPF up-DEGs that
  are contamination: NK 20.4%, pDC 20.0%, Stromal 10.3%, DC 9.4%, T 9.0%, B 7.8% —
  versus Monocytes 2.2%, Macrophages 1.8%, Alveolar macrophages 1.5%, Epithelial 0.8%.
  SoupX agrees (NK 16.3%, B 11.8% … Macrophages 0.3%). Source lineages least affected,
  exactly as in mouse.
- **But SPP1 is NOT a false DEG in human lymphocytes.** padj 1.0 before correction in B,
  T and NK (lfc +1.49 / −0.18 / +0.38; detected in ~6% of cells). Its single
  contamination call is in alveolar macrophages (+2.44, padj 3.4e-10). SPP1 is in the
  human soup (rank 725, and present in genuine empties) but is not *differential* between
  IPF and Control soups: whole-lung macrophage SPP1 is unchanged (lfc +0.07, padj 1.0).
  A false DEG needs the soup to *change* between conditions, not merely contain the gene.
- **CCL18 is the human counterpart of mouse Spp1.** The top human contamination gene,
  called in 5 lineages: T cells +3.26, padj 7.8e-36 → +1.09, ns; NK +1.83, padj 2.5e-4 →
  ns; B +2.39, padj 1.0e-3 → ns. Ambient rank 51. CCL18 is the classic IPF
  pro-fibrotic macrophage chemokine and has **no mouse ortholog**, so symbol matching
  cannot pair it with Spp1 — the parallel is by role, not by gene.
- **Gene-level overlap is small.** Only 10 contamination genes are shared (SPP1, C1QA,
  C1QB, FN1, CD74, CST3, TYROBP, LST1, CAPZA1, CELF2) of 197 mouse and 80 human; 8.6-fold
  above chance (p = 2.2e-7), but in human SPP1/C1QA/C1QB are called only in macrophage
  compartments, so the overlap overstates the lymphoid parallel. GPNMB is in the human
  ambient set (rank 459) but is a *real* macrophage DEG (+1.06, padj 1e-133, unchanged by
  correction), not a false one.
- **Empty droplets (descriptive):** SPP1, APOE, C1QB, CD74, FABP5, CCL18 are all present
  in genuine < 100-UMI droplets. In control libraries they sit at 0.3–0.8× their cell
  share; in the single IPF library with real empties (040I) at 0.8–1.7×, with CCL18 at
  7.6 per 10k UMI vs 0.6–1.2 in control soups. n = 1 IPF library — suggestive only.
- Human contamination is smaller overall: 116 cell-type × gene calls (98 genes) vs 301
  (223 genes) in mouse D14. Mast cells and plasma cells were untestable (< 30 cells).

### Gotchas
- The zUMIs files are **double-gzipped**: `readRDS()` on the `.gz` fails with
  "unknown input format". Strip one layer first (`R.utils::gunzip` to a temp file).
- **Match on `Library_Identity`, never subject name.** Subject 218C owns libraries named
  `219C-a`/`219C-b`; library `210CO` is listed under a non-COPD subject and has no file.
  Cell barcodes are `<Library_Identity>_<barcode>`.
- The GEO **web** page sits behind a bot check; use the FTP mirror
  (`ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/`) for listings and files.
- R's `download.file` default 60 s timeout kills the larger files; `01_download.R` sets
  `options(timeout = 3600)`.
- **`PrepSCTFindMarkers` needs `options(future.globals.maxSize = Inf)`** on the human
  object: future refuses its ~4 GiB of SCT models against a 500 MiB default, even under
  `plan(sequential)` where nothing is copied to a worker. The human `03_extract.R` sets
  it. The mouse `03_extract.R` does not and passed on the current mouse objects, but add
  the line there too if those objects are ever regenerated larger.
- **Never edit an R script while `Rscript` is running it.** Rscript reads the file
  incrementally, so lines appended mid-run get executed after the original end: the
  first human "none" run saved its object correctly, then ran the newly-added merge code
  again and crashed on a freed variable. (Applies to the mouse scripts too.)
- Bash-tool heredocs strip one level of backslashes, so R regexes written that way break
  (`"\\."` arrives as `"\."`). Use character classes (`[.]`) in ad-hoc scripts.

## Third dataset: GSE280003 LPS arm — non-fibrotic mouse lung injury

Added 2026-09-20. The **same GEO series, the same CD45 sorting gate and literally
the same three homeostasis control libraries** as the bleomycin analysis, but the
LPS injury model: acute lung inflammation that resolves without fibrosis. It is
the orthogonal test of whether the contamination findings are about fibrosis or
about injury. Lives in `code_LPS/`, `data_LPS/`, `figures_LPS/`.

### The subset
| GSM | Condition | Timepoint |
|---|---|---|
| GSM8585421-423 | Homeostasis | D00 *(shared with the bleomycin arm)* |
| GSM8585434-436 | LPS | D03 |
| GSM8585448-450 | LPS | D06 |
| GSM8585459-460 | LPS | D15 *(n = 2 — the resolution timepoint)* |

38,002 cells after QC. SingleR returns 12 cell types uncorrected, 13 after DecontX
(which additionally resolves Epithelial cells). **D15 has only n = 2 samples** and
is kept deliberately: it is the timepoint at which an Spp1-high macrophage state
would appear if it appeared at all, so it is what rules out "the LPS timepoints
were simply too early". Despite n = 2 it clears the 30-cell DEG minimum in every
cell type (36 of 36 contrasts tested), and the cut per-timepoint dot-plot figure shows its lineage diagonal
holds. Added 2026-09-20 after an initial D03/D06-only run; adding D15 re-clusters
everything, so any number quoted from that earlier run is superseded.

### Scripts
| Script | Purpose |
|---|---|
| `01_download.R` | 6 LPS libraries; the 3 controls are copied from `data/raw_counts/` |
| `02_pipeline.R` | `CORRECTION` none / decontx (env var override). No SoupX arm |
| `03_extract.R` | Heavy pass per arm → `cache/`, **including `ctmeans_<ARM>.rds`** |
| `03b_ambient_profile.R` | Removed counts per gene |
| `04_contamination.R` | Two artefact flags, burden table, source-lineage table → `contamination_LPS_decontx.xlsx` |
| `04b_pathways.R` | Enrichment of both flag sets (no Enrichr combined scores here) |
| `05_figures.R` | **Supp Fig 4 — the only LPS figure** + the volcano folder |
| `05b_supp_figures.R` | Optional QC figures (marker dot plots, violins, per-timepoint dot plots). Biel cut these from the paper on 2026-09-20: one figure only. The script still runs; its outputs sit in `figures_LPS/_superseded/` and are worth regenerating if a reviewer questions the cell-type calls or the n = 2 at D15 |

### How it differs from the bleomycin pipeline — and why
- **QC runs once, on the uncorrected counts**, and both arms are built from that
  identical cell and gene set, so the ambient subtraction is exact (the human
  dataset's fix). The bleomycin arms were filtered independently and shared only
  96-98% of barcodes. 318 cells that DecontX reduced to zero counts are dropped
  and logged in `qc_log_decontx.rds`.
- **No SoupX arm.** The bleomycin work already established the two methods agree
  on the soup; this dataset is a supplementary check.
- **A second, correction-free artefact flag.** `ctmeans_<ARM>.rds` holds mean
  expression and % expressing per gene per cell type, so 04 can ask where a gene
  is actually expressed. A DEG is **lineage-foreign** when another lineage
  expresses it at least 3x higher. This flag never touches the correction, so
  agreeing with the DecontX flag is real evidence rather than circularity.
  Do not read a high lineage-foreign share as pure soup: it also rises where
  cell-type boundaries are blurry (Monocytes 60%, Endothelial 70% at D03).

### Results (DecontX, D00/D03/D06/D15, 2026-09-20)
- **The soup is the same soup.** Ambient fractions correlate with the bleomycin
  profile at Spearman **0.984**, 20 of the top 25 genes are shared, and the two
  80% ambient sets overlap by 1,647 genes vs 178 expected (9.2-fold). DecontX
  removed 8.7% of counts (26.6M of 307.6M; per-sample median theta 0.9-9.9%).
  Ambient contamination is a property of the tissue and protocol, not the injury.
- **The contamination genes are still myeloid.** PanglaoDB on the strict set:
  Monocytes padj 4.7e-19, Neutrophils 6.6e-17, Macrophages 1.2e-15, B cells
  5.2e-13, Alveolar macrophages 2.4e-11. 1,022 strict calls (D03 570, D06 276,
  D15 176) out of 12,759 up-DEGs; 2,763 lineage-foreign; 385 both.
- **Spp1 is NOT a false DEG at ANY LPS timepoint, D15 included.** Zero strict
  contamination calls across all three timepoints and all cell types. Ambient
  rank 1,065 (in the set, far from the top); Gpnmb rank 2,629, not in the set.
- **The reason is that the Spp1 program is never induced.** Macrophage Spp1 is
  *lower* than homeostasis at every timepoint (D03 lfc -0.37 padj 4.2e-133;
  D06 -0.23, 1.4e-9; D15 -0.41, 1.4e-6), and Gpnmb likewise (D03 -0.51, D15 -1.18).
  This is what makes the D15 result decisive: it is not a timing artefact of
  looking too early. **Caveat:** 48% of control macrophages express Spp1
  (pct.2 = 0.477), so the drop is partly compositional — the CD45 gate at
  homeostasis is alveolar-macrophage-rich, and LPS floods it with recruited cells.
  Do not read it as per-cell repression.
- **Spp1 *is* induced in LPS monocytes at D03 (+3.62, padj 4.7e-8) and it survives
  correction (+2.55, padj 5.2e-6).** A genuine DEG, not a false one — the distinction
  the whole project rests on.
- **S100a8 / S100a9 are this dataset's false DEGs**, and they are neutrophil
  genes: S100a8 in B cells D03 +3.24, padj 1.6e-18 → ns after correction; S100a9
  B cells D03 +2.07, 5.9e-10 → ns; S100a8 T cells D06 +1.77 → ns; S100a9 NK D06
  +1.51 → ns. Neutrophils express them 45-66x higher than the recipient lineage.
  Both are the top two calls of the "shared" set (called at 2+ timepoints).
- **The generalisation this supports:** whichever lineage expands in the injured
  tissue writes the soup, and its markers become false DEGs elsewhere. Spp1 in
  bleomycin fibrosis, S100a8/S100a9 in acute LPS. The false DEG requires the
  source program to be *induced*, not merely present — the same lesson as human
  SPP1 (in the soup, but not differential, so not a false DEG).
- **Source lineage of the lineage-foreign calls:** Neutrophils 584, NK 341,
  T 270, B 266, Basophils 259, NKT 208, DC 206, Monocytes 184, **Macrophages only
  81**. Under LPS the macrophages are not the main source.
- **The artefact-burden gradient does NOT reproduce its bleomycin ordering.**
  No clean myeloid-lowest pattern: at D03 T cells 17.8% and NKT 15.4% sit above
  Macrophages 5.8% and Monocytes 5.0%, but Neutrophils (1.5%) and NK (0.6%) are
  the lowest of all. Partly dilution — LPS induces far more genuine DEGs, enlarging
  the denominator. Do not claim the gradient replicates. Panel E of SuppFig4 shows
  only cell types with >= 20 up-DEGs (`MIN_DEGS_SHOWN`); below that a percentage is
  noise (Stromal cells at D06 = 2 DEGs = 100%). The Excel keeps every row.
- **Lung Fibrosis WP3632 is significant in a non-fibrotic injury** (padj 6.2e-4,
  10/55 genes; TGF-beta WP113 padj 0.057, n.s.). Useful negative control for the
  manuscript: that term is largely generic myeloid/inflammatory genes, so its
  enrichment is **not** evidence of a fibrotic program. The bleomycin WP3632 hit
  (padj 0.019) should be described with that caveat.
- Top pathway terms are inflammatory rather than fibrotic: Type II interferon
  signalling, Tyrobp causal network, chemokine signalling, IL-17A.

### Figure decisions (Biel, 2026-09-20)
- **One figure only.** The LPS work is Supp Fig 4 and nothing else. Panels: A/B UMAPs,
  C/D before-and-after volcanoes (B and T cells, D06), E the DecontX-corrected S100a8
  UMAP, F enrichment. The artefact-burden panel was cut; its table is in
  `contamination_LPS_decontx.xlsx`.
- **Volcano highlight:** labelled genes (S100a8, S100a9, Spp1) get a light-green
  point (`HIGHLIGHT_COL`), with the label text and leader line in black. No legend
  key — the colours are explained in the figure legend.
- The methods paragraph for the paper is `manuscripts/lps_methods.md`.

### How to frame this in the manuscript (asked by Biel, 2026-09-20)
The intended framing was "we confirmed the signature is unique to IPF and fibrosis,
because in a non-fibrotic disease SPP1 is not contaminating". The supportable
version is narrower, in two places:
- **Supported:** in non-fibrotic LPS injury, at three timepoints spanning peak
  inflammation to resolution, Spp1 never becomes a false DEG — while ambient
  contamination itself is plainly present (same soup, same myeloid enrichment,
  S100a8/S100a9 leaking into lymphocytes). So the Spp1 artefact is not a generic
  consequence of lung injury or of scRNA-seq, and it tracks the fibrotic program.
- **Not supported: "unique to IPF".** In the human IPF data SPP1 is *also* not a
  false DEG (padj 1.0 in B/T/NK); CCL18 plays that role. The species-level claim is
  about the *role* (dominant injury-macrophage transcript), not the gene SPP1.
Write it as: the contaminating gene is whichever injury program is induced, that
program is fibrosis-specific in bleomycin, and it is absent in LPS.

### Gotchas
- Sample titles and accessions do **not** run in the same order: LPS D15 CD45 is
  GSM8585459/460 while GSM8585461 is LPS D15 IMrec. Map by position in the series
  matrix (`.../GSE280nnn/GSE280003/matrix/`), never by assuming a contiguous block.
- The series holds 81 samples across four sort gates (AM, CD45, IMrec, IMres).
  Only **CD45** is comparable to the bleomycin analysis.
- `04_contamination.R` warns if a cell type was DE-tested before correction but
  not after; such calls would be artefacts of independent annotation. It did not
  fire on the current objects.

## Cross-dataset analyses (`code_all/`, added 2026-10-24, post-doublet numbers)

All read caches only and loop over BLM / LPS / Human from `datasets.R`. Set
`DATA_ROOT=E:/solo-project-rna-contamination/_pre_doublets` to run one on the snapshot.

| Script | Question | Output |
|---|---|---|
| `01_soup_vs_lineage.R` | Is the soup in B / T / NK the same as the whole soup? | `soup_vs_lineage.xlsx`, `SoupVsLineage_*` |
| `02_cell_proportions.R` | Are source lineages expanded, or inducing more transcript per cell? | `cell_proportions.xlsx`, `CellProportions_*` |
| `03_deg_pathways.R` | Do B / T / NK DEG pathways (GO BP + WikiPathways) change with correction? | `deg_pathways.xlsx`, `DEGPathways_*` |
| `04_doublet_comparison.R` | Do the findings survive doublet removal? | `doublet_comparison.xlsx` |
| `05_soup_convergence.R` | Do DecontX and SoupX agree on the top-100 soup, whole and in T cells; what do the agreed genes mark? (`DATASET=BLM` default, or `Human`) | `soup_convergence_<DS>.xlsx`, `SoupConvergence_<DS>` |

- **Soup convergence (05), BLM.** Top 100 = genes ranked by removed counts after
  dropping soup housekeeping (mito, ribosomal incl. Rplp*/Rpsa, Gm/AY, Hb, Malat1 -
  unfiltered, 64 of the top 100 are housekeeping). Whole soup: 91 / 100 shared by
  DecontX and SoupX; T-cell soup: 79 / 100; 78 of the 79 T-cell agreed genes are in
  the whole-soup agreed set (T-only: Lsp1). Both agreed sets are myeloid by
  PanglaoDB (Monocytes 7e-9 / 3e-8, DC, Langerhans, Macrophages) and share the same
  pathways (actin cytoskeleton, G13, microglia phagocytosis, Macrophage Markers).
  **Spp1 is rank 87 in the whole soup but rank 15 in the T-cell soup** - same soup,
  but a larger share of what T cells receive. C1qa and Fabp5 enter only the T-cell
  top 100. Gpnmb is in neither.
- **How the three gene sets differ (for the methods):** the ambient profile ranks
  genes by counts the correction removed (03b); the ambient set is the genes covering
  80% of them; a strict contamination call (false DEG) is a gene up before
  correction (padj < 0.05, log2FC > 0.58), not significant after, AND in the ambient
  set (04). The first two describe the soup; only the third changes a result.

- **Soup by lineage (01).** Per-lineage removed counts come from 03b
  (`ambient_by_celltype_<ARM>.rds`, lineage = uncorrected-arm label). The soup a
  lymphocyte receives is the same soup: Spearman vs whole soup 0.77-0.89 (BLM),
  0.96-0.97 (LPS), 0.55-0.64 (human, fewer lymphocytes); 145-180 of the top 200
  shared. Every list's top PanglaoDB hits are Monocytes / Macrophages / DC (human: DC
  first). The false-DEG lists are where lineages differ: BLM T cells myeloid
  (Monocytes 1e-17), LPS B cells **Neutrophils** (1e-15); human lists too short (4-9 genes).
- **Expansion vs induction (02).** log2FC(contribution) = log2FC(share of cells) +
  log2FC(per-cell expression), uncorrected arm. **BLM: macrophages are NOT expanded**
  (share 21% -> 17% at D14) - the Spp1 rise is per-cell (+4.1 log2, ~17x); monocytes
  both expand (+1.0) and induce (+3.3). **LPS: neutrophils expand** (3% -> 13% at D03,
  +1.8 log2) with S100a8 per cell flat (-0.4). Human: macrophage CCL18 is induction
  (+2.3) not expansion (-0.55). No proportion shift reaches padj < 0.05 (quasibinomial
  GLM, n = 3): describe expansion as a trend.
- **DEG pathways (03).** Corrections reshape lymphocyte pathway results heavily (BLM
  T cells D14: 147 significant terms -> 4 kept), and every disease-associated term
  (keyword list fixed in the script) significant before is lost after in BLM. **But
  correction does not single them out:** in BLM T D14 96.7% of the other terms are lost
  too (Fisher p = 1); the only significant preferential loss is LPS B cells D03
  (5/5 vs 24%, p = 0.002). Supported wording: contamination inflates lymphocyte
  pathway lists wholesale, and the myeloid / inflammatory terms in them do not survive
  correction. Not supported: correction removes disease pathways specifically.

### Gotchas found in this rerun
- `pmax(0, M)` drops a matrix's dims (the first argument sets the attributes): write
  `pmax(M, 0)`. This flattened the first `ambient_by_celltype_*.rds`; repaired by
  reshaping, and the 03b scripts are fixed.
- ggalluvial 0.12.6 under ggplot2 4.0 draws **no flows** with the default xspline curve
  or with `colour = NA`: use `curve_type = "sigmoid"` and no outline argument.
- Do not start any other R process while a 02 pipeline runs: SCTransform leaves ~0.1 GB
  free and a second R fails with "Insufficient system resources" (or kills the first).
- `Rscript -e` one-liners containing `|` or nested quotes break in Git Bash on Windows;
  put ad-hoc code in a scratch .R file.

## Removed datasets

Removed 2026-09-12 to keep the project to the single dataset with the clearest results,
and because the human datasets were too computationally expensive on 6.3 GB of RAM.
Nothing in `code/` references them. Each is fully re-downloadable from the recipe below;
the old per-dataset scripts differed from the mouse pipeline only in the details noted.

### GSE128033 — human IPF lung (Morse et al., ERJ 2019)
- Download: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE128nnn/GSE128033/suppl/GSE128033_RAW.tar`
- 10 Control + 8 IPF, ~24–30k cells, 10x 3-prime v2. Old 10x file naming inside the tar
  (`{GSM}_{name}_genes.tsv.gz`, rename to `features.tsv.gz`).
- Pipeline differences: `^MT-` (uppercase) mito regex, `HumanPrimaryCellAtlasData()` for
  SingleR, `hsapiens_gene_ensembl` in biomaRt.
- **Unresolved question if you return to it:** it was never confirmed whether these cells
  are CD45-sorted or whole-tissue dissociation. That affects QC thresholds, expected cell
  types, and comparability. Check the paper's methods first.
- It was also the one dataset still on SoupX rather than DecontX, and its comparison
  figures were never successfully produced (18 samples exceeded memory).

| GSM | Sample | Condition | Lobe |
|---|---|---|---|
| GSM3660641 | SC14NOR | Control | unknown |
| GSM3660642 | SC31NOR | Control | unknown |
| GSM3660643 | SC31DNOR | Control | unknown |
| GSM3660644 | SC45NOR | Control | unknown |
| GSM3660645 | SC56NOR | Control | unknown |
| GSM3660646 | SC59NOR | Control | unknown |
| GSM3660647 | SC155NORLOW | Control | lower |
| GSM3660648 | SC156NORUP | Control | upper |
| GSM3660649 | SC228NORbal_frozen | Control | bal |
| GSM3660650 | SC249NORbal_fresh | Control | bal |
| GSM3660651 | SC87IPFLOW | IPF | lower |
| GSM3660652 | SC88IPFUP | IPF | upper |
| GSM3660653 | SC89IPFLOW | IPF | lower |
| GSM3660654 | SC93IPFLOW | IPF | lower |
| GSM3660655 | SC94IPFUP | IPF | upper |
| GSM3660656 | SC95IPFLOW | IPF | lower |
| GSM3660657 | SC153IPFLOW | IPF | lower |
| GSM3660658 | SC154IPFUP | IPF | upper |

### GSE136103 — liver fibrosis, both species (Ramachandran et al., Nature 2019)
- Download (one ~416 MB tarball serves both species):
  `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136103/suppl/GSE136103_RAW.tar`
- Old 10x file naming inside the tar, same rename as above.
- CD45-negative liver and PBMC (Blood1–4) samples were deliberately excluded, to stay
  under the SCTransform cell ceiling and because the hypothesis concerns the CD45+
  compartment.

**Mouse CCl4 liver** — n = 1 per group, so DEGs and volcanoes were never valid and were
deliberately not produced.

| GSM | Sample | Condition |
|---|---|---|
| GSM4041174 | Mouse_healthy | Control |
| GSM4041175 | Mouse_fibrotic | CCl4 |

**Human cirrhotic liver, CD45+** — n = 5 per group, DEGs valid.

| GSM | Sample | Condition |
|---|---|---|
| GSM4041150 | Healthy1_Cd45+ | Healthy |
| GSM4041153 | Healthy2_Cd45+ | Healthy |
| GSM4041155 | Healthy3_Cd45+ | Healthy |
| GSM4041158 | Healthy4_Cd45+ | Healthy |
| GSM4041160 | Healthy5_Cd45+ | Healthy |
| GSM4041161 | Cirrhotic1_Cd45+ | Cirrhotic |
| GSM4041164 | Cirrhotic2_Cd45+ | Cirrhotic |
| GSM4041166 | Cirrhotic3_Cd45+ | Cirrhotic |
| GSM4041168 | Cirrhotic4_Cd45+ | Cirrhotic |
| GSM4041169 | Cirrhotic5_Cd45+ | Cirrhotic |

### What these datasets showed before removal
Worth knowing if you ever reconsider. The myeloid/MHC-II ambient signature (`Cd74`,
`Lyz2`, `Apoe`, `C1qa/b/c`, cathepsins, `Tyrobp`, MHC-II) replicated in all three. The
*specific* Spp1/Gpnmb identity did not: in human cirrhosis the dominant false-DEG axis
was immunoglobulin/plasma-cell (`IGKC`, `IGHG1-4`, `JCHAIN`, `MZB1`), and
`SPP1`/`GPNMB`/`TREM2` were absent from the DE-derived contamination set; in mouse CCl4
liver, Spp1 ranked 430th and Gpnmb 448th in the ambient profile. The draft manuscript's
closing NASH paragraph is written as a prediction, but it was in fact tested, with that
mixed outcome.
