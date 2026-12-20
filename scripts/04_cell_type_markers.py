# step 4: find marker genes for each cluster to see what cell types we have

import os
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
os.makedirs("results/objects", exist_ok=True)

# load the clustered data from script 03
adata = sc.read_h5ad("results/objects/03_clustered_umap.h5ad")

# run wilcoxon test to find top genes for each leiden cluster (automatically uses adata.raw)
print("Finding marker genes for all 14 clusters...")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")

# pull out the top 5 marker genes per cluster into a clean table
clusters = sorted(adata.obs["leiden"].unique(), key=int)
rows = []
for cl in clusters:
    df_cl = sc.get.rank_genes_groups_df(adata, group=cl).head(5)
    df_cl.insert(0, "Leiden_Cluster", cl)
    rows.append(df_cl[["Leiden_Cluster", "names", "scores", "logfoldchanges", "pvals_adj"]])

markers_df = pd.concat(rows, ignore_index=True)
markers_df.to_csv("results/tables/04_top_markers_per_cluster.csv", index=False)

# check how our clusters line up with the published labels (if available)
if "clusters" in adata.obs.columns:
    overlap = pd.crosstab(adata.obs["leiden"], adata.obs["clusters"])
    overlap.to_csv("results/tables/04_leiden_vs_published_overlap.csv")

# plot 1: dotplot of the top 3 marker genes for each cluster
sc.pl.rank_genes_groups_dotplot(
    adata,
    n_genes=3,
    standard_scale="var",
    show=False
)
plt.savefig("results/figures/04_marker_genes_dotplot.png", dpi=300, bbox_inches="tight")
plt.close()

# plot 2: check classic neurogenesis & brain cell-type markers
known_markers = [
    "Sox2", "Hes5", "Aqp4",       # radial glia / astrocytes
    "Eomes", "Neurog2", "Neurod1", # intermediate progenitors / neuroblasts
    "Dcx", "Prox1", "Snap25",     # immature & mature granule neurons
    "Mbp", "Plp1",                # oligodendrocytes
    "C1qa", "Ctss"                # microglia
]
# keep only markers actually present in our dataset so it doesn't error
present_markers = [g for g in known_markers if g in adata.raw.var_names]

sc.pl.dotplot(
    adata,
    var_names=present_markers,
    groupby="leiden",
    standard_scale="var",
    show=False
)
plt.savefig("results/figures/04_known_brain_markers_dotplot.png", dpi=300, bbox_inches="tight")
plt.close()

# save object for script 05
adata.write("results/objects/04_markers_computed.h5ad")

# print a quick summary of the top 3 markers per cluster
print("\n--- Top 3 Marker Genes per Cluster ---")
for cl in clusters:
    top3 = markers_df[markers_df["Leiden_Cluster"] == cl]["names"].head(3).tolist()
    print(f"Cluster {cl:>2}: {', '.join(top3)}")

print("\nSaved marker tables to results/tables/ and dotplots to results/figures/")
