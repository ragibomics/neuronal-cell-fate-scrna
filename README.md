# Neuronal Cell-Fate scRNA-seq Analysis (Mouse Dentate Gyrus)

A reproducible single-cell RNA-seq workflow built in Python (`scanpy` / `scvelo`) to explore cell types, transcription factor dynamics, and lineage transitions during mouse hippocampal neurogenesis.

## Dataset
* **Source:** Mouse Dentate Gyrus neurogenesis (10x Genomics, Hochgerner et al., *Nature Neuroscience* 2018), loaded via `scvelo`.
* **Raw dimensions:** 2,930 cells × 13,913 genes.

## Pipeline Overview
The workflow is split into modular scripts inside `scripts/` and can be run end-to-end with `./run_all.sh`:
1. `00_download_data.py` — Downloads and saves the raw `.h5ad` file locally.
2. `01_qc_and_filtering.py` — Computes QC metrics and filters outliers (3-MAD cutoff on log counts/genes, >10% mitochondrial RNA, genes in <3 cells).
3. `02_norm_and_pca.py` — Normalizes counts (CP10K + log1p), checks PC1 correlation with sequencing depth, selects top 2,000 HVGs, and runs PCA.
4. `03_clustering_umap.py` — Builds the k-NN graph (30 PCs), computes UMAP, and clusters cells with Leiden (`resolution=0.6`).
5. `04_cell_type_markers.py` — Runs Wilcoxon rank-sum tests to identify cluster marker genes and compares them against known brain markers.
6. `05_tf_fate_analysis.py` — Tracks 10 neurogenesis transcription factors (*Sox2, Sox9, Hes5, Eomes, Neurog2, Sox11, Neurod2, Prox1, Olig1, Olig2*) and maps state transitions with PAGA.

## Key Results

### 1. Quality Control & Normalization
| Metric | Value |
| :--- | :--- |
| Cells before QC | 2,930 |
| Cells after QC | 2,638 (90.0% retained) |
| Genes after QC (min 3 cells) | 13,016 |
| PC1 vs. Log Library Size (before norm) | \|r\| = 0.8906 |
| PC1 vs. Log Library Size (after norm) | \|r\| = 0.2144 |

Normalization sharply reduced the sequencing-depth artifact on PC1 so downstream clustering reflects biological variation rather than library size.

![PCA Before vs After Normalization](results/figures/02_pca_before_vs_after_norm.png)

### 2. Clustering & Cell Types
Leiden clustering (`resolution=0.6`) identified **14 clusters** that align closely with the published cell types, recovering radial glia (*Fabp7, Dbi*), neuroblasts (*Igfbpl1, Tubb5*), mature granule neurons (*Ddn, Cplx2*), astrocytes (*Atp1a2, Slc1a2*), oligodendrocytes (*Olig1, Mog, Plp1*), and GABAergic interneurons (*Gad1*).

![Leiden vs Published Cell Types](results/figures/03_umap_leiden_vs_published.png)

### 3. Transcription Factor Dynamics & Cell-Fate Trajectory
Tracking master regulators across cell states shows the expected shift from stem/glial TFs (*Sox2, Sox9, Hes5*) through intermediate progenitor/neuroblast regulators (*Eomes, Neurog2, Sox11*) to mature neuronal (*Neurod2, Prox1*) and oligodendrocyte (*Olig1, Olig2*) fates.

![TF Lineage Matrixplot](results/figures/05_tf_lineage_matrixplot.png)
![PAGA Trajectory](results/figures/05_paga_trajectory.png)

## How to Reproduce
```bash
conda env create -f environment.yml
conda activate scrna
./run_all.sh
