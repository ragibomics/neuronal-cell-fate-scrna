# step 3: build neighbor graph, run UMAP, and cluster cells with Leiden

import os
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/objects", exist_ok=True)

# load PCA object from script 02
adata = sc.read_h5ad("results/objects/02_norm_pca.h5ad")
print(f"Loaded data: {adata.n_obs} cells")

# build k-nearest neighbor graph using top 30 PCs
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=42)

# compute 2D UMAP layout
sc.tl.umap(adata, random_state=42)

# group cells into clusters using Leiden algorithm
sc.tl.leiden(adata, resolution=0.6, random_state=42)
n_clusters = adata.obs["leiden"].nunique()
print(f"Found {n_clusters} Leiden clusters")

# save cluster sizes to a csv table
cluster_counts = adata.obs["leiden"].value_counts().reset_index()
cluster_counts.columns = ["Leiden_Cluster", "Cell_Count"]
cluster_counts.to_csv("results/tables/03_cluster_counts.csv", index=False)

# plot 1: UMAP colored by our Leiden clusters
fig, ax = plt.subplots(figsize=(7, 5.5))
sc.pl.umap(adata, color="leiden", legend_loc="on data", ax=ax, show=False, title="Leiden Clustering (resolution=0.6)")
plt.savefig("results/figures/03_umap_leiden.png", dpi=300, bbox_inches="tight")
plt.close()

# plot 2: compare our clusters side-by-side with the published cell types (if present)
if "clusters" in adata.obs.columns:
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
    sc.pl.umap(adata, color="leiden", legend_loc="on data", ax=axes[0], show=False, title="Our Leiden Clusters")
    sc.pl.umap(adata, color="clusters", ax=axes[1], show=False, title="Published Cell Types (Hochgerner et al.)")
    plt.tight_layout()
    plt.savefig("results/figures/03_umap_leiden_vs_published.png", dpi=300, bbox_inches="tight")
    plt.close()

# save clustered object for script 04
adata.write("results/objects/03_clustered_umap.h5ad")

print("\n--- Cells per Leiden Cluster ---")
print(cluster_counts.to_string(index=False))
print("\nSaved UMAP plots to results/figures/ and object to results/objects/03_clustered_umap.h5ad")
