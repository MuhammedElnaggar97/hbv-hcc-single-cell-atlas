"""
Subset the 8-dataset atlas to the 3,000 HVGs and save a slim upload-ready file
for Kaggle scVI training. The full 14,685-gene atlas remains on disk and is
used downstream after we get the trained latent space back from Kaggle.

Output: 05_Outputs/kaggle_upload/atlas_primary_8_hvg_for_scvi.h5ad (~1.5 GB)
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
import scipy.sparse as sp
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_PATH = BASE / "05_Outputs/pre_integration/atlas_primary_8_concat_hvg_pca.h5ad"
OUT_DIR = BASE / "05_Outputs/kaggle_upload"
OUT_DIR.mkdir(exist_ok=True)
OUT_PATH = OUT_DIR / "atlas_primary_8_hvg_for_scvi.h5ad"

print(f"Loading full atlas: {IN_PATH.name}")
a = ad.read_h5ad(IN_PATH)
print(f"Full shape: {a.shape}")
print(f"HVG count: {int(a.var['highly_variable'].sum())}")

# Subset to HVGs only
a_hvg = a[:, a.var["highly_variable"]].copy()
print(f"HVG-subset shape: {a_hvg.shape}")

# Sanity: counts layer is integer
counts = a_hvg.layers["counts"]
data = counts.data if sp.issparse(counts) else np.asarray(counts).ravel()
assert np.all(data == np.floor(data)), "counts layer is not integer!"
print(f"counts layer integer check: PASSED (max={int(data.max())}, nnz={int(counts.nnz if sp.issparse(counts) else (counts>0).sum())})")

# Drop pre-integration PCA/UMAP from this slim file (recompute on Kaggle)
# Keep only the essentials for scVI training
for k in list(a_hvg.obsm.keys()):
    if k in ("X_pca", "X_umap"):
        del a_hvg.obsm[k]
        print(f"  Dropped obsm['{k}'] (will be recomputed post-integration)")

# Drop obsp graphs too (they take space)
for k in list(a_hvg.obsp.keys()):
    del a_hvg.obsp[k]
    print(f"  Dropped obsp['{k}']")

# Drop the `uns` from Scanpy that holds neighbors info
if "neighbors" in a_hvg.uns:
    del a_hvg.uns["neighbors"]
if "umap" in a_hvg.uns:
    del a_hvg.uns["umap"]
if "pca" in a_hvg.uns:
    del a_hvg.uns["pca"]

# Clean string columns for safe write
def fix_df(df):
    df.index = pd.Index([str(x) for x in df.index], dtype=object)
    new = {}
    for col in df.columns:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            new[col] = pd.Categorical(
                [str(x) if pd.notna(x) else None for x in s],
                categories=[str(c) for c in s.cat.categories],
                ordered=s.cat.ordered,
            )
        elif pd.api.types.is_string_dtype(s):
            new[col] = pd.Series([str(x) if pd.notna(x) else None for x in s], index=df.index, dtype=object)
        else:
            new[col] = s
    return pd.DataFrame(new, index=df.index)
a_hvg.obs = fix_df(a_hvg.obs)
a_hvg.var = fix_df(a_hvg.var)

print(f"\nFinal slim object:")
print(f"  Shape: {a_hvg.shape}")
print(f"  obs cols: {list(a_hvg.obs.columns)}")
print(f"  var cols: {list(a_hvg.var.columns)}")
print(f"  Layers: {list(a_hvg.layers.keys())}")
print(f"  obsm: {list(a_hvg.obsm.keys())}")

print(f"\nWriting to {OUT_PATH}...")
a_hvg.write_h5ad(OUT_PATH)
size_gb = OUT_PATH.stat().st_size / 1e9
print(f"Saved. Size: {size_gb:.2f} GB")
