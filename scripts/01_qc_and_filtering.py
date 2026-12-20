# step 1: check cell quality, make QC plots, and filter out bad cells/genes

import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")  # saves plots without trying to open a popup window in WSL
import matplotlib.pyplot as plt

# make sure output folders exist
os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/objects", exist_ok=True)

# load the raw data we downloaded
adata = sc.read_h5ad("data/dentategyrus_raw.h5ad")
cells_before = adata.n_obs
genes_before = adata.n_vars
print(f"Loaded raw data: {cells_before} cells, {genes_before} genes")

# flag mitochondrial genes (mouse genes start with 'mt-', checking both cases to be safe)
adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
n_mt_genes = int(adata.var["mt"].sum())
print(f"Found {n_mt_genes} mitochondrial genes")

# compute basic QC stats for each cell
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

# plot 1: violin plots before filtering
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.4,
    multi_panel=True,
    show=False
)
plt.savefig("results/figures/01_qc_violin_before.png", dpi=300, bbox_inches="tight")
plt.close()

# plot 2: scatter plot of total counts vs detected genes
fig, ax = plt.subplots(figsize=(6, 5))
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt", ax=ax, show=False)
plt.title("QC before filtering: Total counts vs Genes")
plt.savefig("results/figures/01_qc_scatter_before.png", dpi=300, bbox_inches="tight")
plt.close()

# helper to flag extreme outliers using MAD (median absolute deviation)
def is_outlier(metric, nmads=5):
    med = np.median(metric)
    mad = np.median(np.abs(metric - med))
    if mad == 0:
        return np.zeros(len(metric), dtype=bool)
    return (metric < med - nmads * mad) | (metric > med + nmads * mad)

# flag cells that are extreme outliers in total counts or gene count, or have >10% mito RNA
outlier_counts = is_outlier(np.log1p(adata.obs["total_counts"]), nmads=3)
outlier_genes = is_outlier(np.log1p(adata.obs["n_genes_by_counts"]), nmads=3)
high_mito = adata.obs["pct_counts_mt"] > 10

adata.obs["qc_outlier"] = outlier_counts | outlier_genes | high_mito

# filter out bad cells and genes seen in fewer than 3 cells
adata_clean = adata[~adata.obs["qc_outlier"]].copy()
sc.pp.filter_genes(adata_clean, min_cells=3)

cells_after = adata_clean.n_obs
genes_after = adata_clean.n_vars

# save a neat summary table for the README
summary = pd.DataFrame({
    "Metric": [
        "Cells before QC",
        "Cells removed (total count outlier)",
        "Cells removed (gene count outlier)",
        "Cells removed (high mito > 10%)",
        "Cells after QC",
        "Genes before QC",
        "Genes after QC (min 3 cells)"
    ],
    "Count": [
        cells_before,
        int(outlier_counts.sum()),
        int(outlier_genes.sum()),
        int(high_mito.sum()),
        cells_after,
        genes_before,
        genes_after
    ]
})
summary.to_csv("results/tables/01_qc_summary.csv", index=False)

# save the cleaned dataset for script 02
adata_clean.write("results/objects/01_qc_filtered.h5ad")

print("\n--- QC Summary ---")
print(summary.to_string(index=False))
print("\nSaved figures to results/figures/ and cleaned data to results/objects/01_qc_filtered.h5ad")
