#!/usr/bin/env bash
# run the whole scRNA-seq pipeline from start to finish

set -e  # stop immediately if any script throws an error

echo "Starting neuronal cell-fate scRNA-seq pipeline..."

python scripts/00_download_data.py
python scripts/01_qc_and_filtering.py
python scripts/02_norm_and_pca.py
python scripts/03_clustering_umap.py
python scripts/04_cell_type_markers.py
python scripts/05_tf_fate_analysis.py

echo "All done! Check results/figures and results/tables."
