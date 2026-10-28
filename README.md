# RNA-poisoning
RStudio scripts evaluating how disease-associated ambient RNA poisons transcriptomic datasets.

# Abstract

Single-cell RNA sequencing (scRNA-seq) has enabled profiling of cell populations at unprecedented resolution. Datasets and atlases are now widely shared and reused, so they need rigorous quality control, especially for artifacts that mimic biology. In droplet-based scRNA-seq, ambient RNA released during tissue dissociation can be encapsulated with intact cells and wrongly assigned to them. Importantly, RNA contamination is assumed to be uniform. Here, we show that ambient RNA is not homogeneous but highly dependent on disease-relevant cell types and transcripts. As a result, the ambient contamination mimics plausible biological pathways and imprints disease signatures onto unrelated cells. For instance, in pulmonary fibrosis, pro-fibrotic macrophages contaminate multiple non-macrophage populations, whereas in LPS-induced lung inflammation, neutrophil granule transcripts dominate the contaminating pool instead. These findings are replicated in mouse and human datasets and extend to a public cell atlas. Two independent methods, SoupX and DecontX, agree on the affected genes and populations of origin. Ambient RNA correction should therefore be a required step before differential analysis and atlas deposition.


