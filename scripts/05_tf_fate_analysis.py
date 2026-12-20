# step 5: look at transcription factors driving neuronal fate and map cell-state transitions with PAGA

import os
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/objects", exist_ok=True)

# load the data from script 04
adata = sc.read_h5ad("results/objects/04_markers_computed.h5ad")

# use published cell type names if available, otherwise fall back to our leiden clusters
group_key = "clusters" if "clusters" in adata.obs.columns else "leiden"
print(f"Running transcription factor and trajectory analysis grouped by: {group_key}")

# key transcription factors across neural stem cells, neuroblasts, mature neurons, and glia
tfs_to_check = [
    "Sox2", "Sox9", "Hes5",        # neural stem cells / radial glia / astrocytes
    "Eomes", "Neurog2", "Neurod1", # intermediate progenitors & early neuroblasts
    "Sox11", "Neurod2", "Prox1",   # neuronal differentiation & granule fate
    "Olig1", "Olig2"               # oligodendrocyte lineage
]

# keep only the ones actually present in our dataset
present_tfs = [tf for tf in tfs_to_check if tf in adata.raw.var_names]
print(f"Found {len(present_tfs)} target TFs in dataset: {', '.join(present_tfs)}")

# plot 1: UMAP grid showing where key TFs are switched on
umap_tfs = present_tfs[:9]  # keep it to a clean 3x3 grid
sc.pl.umap(
    adata,
    color=umap_tfs,
    ncols=3,
    use_raw=True,
    color_map="viridis",
    show=False
)
plt.savefig("results/figures/05_tf_umap_grid.png", dpi=300, bbox_inches="tight")
plt.close()

# plot 2: matrixplot of TF expression across all cell types
sc.pl.matrixplot(
    adata,
    var_names=present_tfs,
    groupby=group_key,
    use_raw=True,
    standard_scale="var",
    cmap="magma",
    show=False
)
plt.savefig("results/figures/05_tf_lineage_matrixplot.png", dpi=300, bbox_inches="tight")
plt.close()

# save a csv table of average TF expression per cell type
raw_df = pd.DataFrame(
    adata.raw[:, present_tfs].X.toarray() if hasattr(adata.raw.X, "toarray") else adata.raw[:, present_tfs].X,
    columns=present_tfs,
    index=adata.obs_names
)
raw_df[group_key] = adata.obs[group_key].values
tf_means = raw_df.groupby(group_key, observed=False).mean().round(3)
tf_means.to_csv("results/tables/05_tf_expression_by_celltype.csv")

# run PAGA to map how cell states connect to each other along the developmental trajectory
sc.tl.paga(adata, groups=group_key)
fig, ax = plt.subplots(figsize=(8, 6))
sc.pl.paga(adata, threshold=0.05, node_size_scale=1.5, edge_width_scale=0.8, ax=ax, show=False)
plt.title("PAGA Cell-Fate Connectivity Graph")
plt.savefig("results/figures/05_paga_trajectory.png", dpi=300, bbox_inches="tight")
plt.close()

# save final analyzed dataset
adata.write("results/objects/05_final_analyzed.h5ad")

print("\n--- Mean TF Expression (top 5 rows preview) ---")
print(tf_means.head().to_string())
print("\nDone! Saved TF plots, PAGA graph, and CSV table.")
