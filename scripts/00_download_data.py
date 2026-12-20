# download the dentate gyrus dataset (Hochgerner et al.) and save it locally

import os
import scvelo as scv

# make sure the data folder is there
os.makedirs("data", exist_ok=True)
out_file = "data/dentategyrus_raw.h5ad"

print("Downloading dataset...")
adata = scv.datasets.dentategyrus()

print(f"Done! Got {adata.n_obs} cells and {adata.n_vars} genes.")

# save locally so we don't have to download it again
adata.write(out_file)
print(f"Saved to {out_file}")
