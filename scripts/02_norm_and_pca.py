# step 2: normalize counts, check if PC1 tracks sequencing depth, pick HVGs, and run PCA

import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/objects", exist_ok=True)

# load the QC-filtered data
adata = sc.read_h5ad("results/objects/01_qc_filtered.h5ad")
print(f"Loaded filtered data: {adata.n_obs} cells, {adata.n_vars} genes")

# --- check 1: PCA on un-normalized log counts (to see the sequencing depth effect) ---
adata_unnorm = adata.copy()
sc.pp.log1p(adata_unnorm)
sc.tl.pca(adata_unnorm, n_comps=30, svd_solver="arpack")

log_lib_size = np.log1p(adata.obs["total_counts"].values)
corr_before = abs(np.corrcoef(adata_unnorm.obsm["X_pca"][:, 0], log_lib_size)[0, 1])

# --- actual normalization ---
# scale each cell to 10,000 total counts, then log-transform
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# freeze all 13,016 normalized genes in adata.raw so we can use them for marker genes later
adata.raw = adata

# find the top 2,000 most variable genes
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
sc.pl.highly_variable_genes(adata, show=False)
plt.savefig("results/figures/02_highly_variable_genes.png", dpi=300, bbox_inches="tight")
plt.close()

# keep only HVGs for PCA and clustering, then scale genes to unit variance
adata = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver="arpack")

# --- check 2: PC1 vs library size after normalization ---
corr_after = abs(np.corrcoef(adata.obsm["X_pca"][:, 0], log_lib_size)[0, 1])

# save the before/after correlation table
confounder_df = pd.DataFrame({
    "Stage": ["Un-normalized (log1p only)", "Normalized (CP10K + log1p + HVGs)"],
    "Abs_Corr_PC1_vs_LogLibrarySize": [round(corr_before, 4), round(corr_after, 4)]
})
confounder_df.to_csv("results/tables/02_pca_confounder_check.csv", index=False)

# plot 1: side-by-side PCA colored by total_counts (before vs after normalization)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
sc.pl.pca(adata_unnorm, color="total_counts", ax=axes[0], show=False, title=f"Before norm (|r| = {corr_before:.2f})")
sc.pl.pca(adata, color="total_counts", ax=axes[1], show=False, title=f"After norm (|r| = {corr_after:.2f})")
plt.tight_layout()
plt.savefig("results/figures/02_pca_before_vs_after_norm.png", dpi=300, bbox_inches="tight")
plt.close()

# plot 2: PCA elbow plot to see how many PCs capture real signal
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True, show=False)
plt.savefig("results/figures/02_pca_variance_ratio.png", dpi=300, bbox_inches="tight")
plt.close()

# save object for script 03
adata.write("results/objects/02_norm_pca.h5ad")

print("\n--- Confounder Check (PC1 vs Log Library Size) ---")
print(confounder_df.to_string(index=False))
print("\nSaved figures and PCA object to results/objects/02_norm_pca.h5ad")
