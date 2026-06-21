"""
Stage 4.5 — Pre-integration prep on the 9 primary datasets.

Tasks:
  1. Concatenate 9 primary datasets (exclude GSE282701_nonB_HCC) via inner-join on genes
  2. Add batch labels: dataset, Platform, Etiology
  3. HVG selection: seurat_v3, n_top_genes=3000, batch_key='dataset', layer='counts'
  4. PCA on log-normalized X subset to HVGs
  5. UMAP on PCA embedding
  6. Plots colored by dataset / Platform / Etiology (uncorrected — for batch effect visual)
  7. Save the concatenated AnnData (for Stage 5 scVI input)

Outputs:
  - 05_Outputs/pre_integration/atlas_primary_9_concat_hvg_pca.h5ad
  - 05_Outputs/pre_integration/hvg_list.csv
  - 05_Outputs/pre_integration/sanity_umap_by_dataset.png
  - 05_Outputs/pre_integration/sanity_umap_by_platform.png
  - 05_Outputs/pre_integration/sanity_umap_by_etiology.png
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import scanpy as sc
import numpy as np
import scipy.sparse as sp
from pathlib import Path

sc.settings.verbosity = 2

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_DIR = BASE / "05_Outputs/normalized"
OUT_DIR = BASE / "05_Outputs/pre_integration"
OUT_DIR.mkdir(exist_ok=True)

# Primary 9 datasets (Design A — thesis defense atlas)
primary_files = [
    ("GSE112271", "GSE112271_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE124395", "GSE124395_metadata_fixed.h5ad", "mCEL-Seq2", "Healthy"),
    ("GSE129933", "GSE129933_metadata_fixed.h5ad", "10x",       "Healthy"),
    ("GSE136103", "GSE136103_metadata_fixed.h5ad", "10x",       "Healthy"),
    ("GSE140228", "GSE140228_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE149614", "GSE149614_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE151530", "GSE151530_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE156625", "GSE156625_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE282701", "GSE282701_metadata_fixed.h5ad", "SeekOne",   "HBV-HCC"),
]

print(f"\nLoading {len(primary_files)} primary datasets...")
adatas = {}
for ds, fname, platform, etiology in primary_files:
    p = IN_DIR / fname
    a = ad.read_h5ad(p)
    a.obs["dataset"]  = ds
    a.obs["Platform"] = platform
    a.obs["Etiology"] = etiology
    a.obs["batch_id"] = ds  # alias for scVI convention
    # Standardize var_names to gene symbols (string)
    a.var_names = pd.Index([str(g) for g in a.var_names], dtype=object)
    a.obs_names = pd.Index([f"{ds}_{b}" for b in a.obs_names], dtype=object)
    print(f"  {ds}: {a.shape}, platform={platform}, etiology={etiology}")
    adatas[ds] = a

print(f"\nConcatenating with inner gene join...")
keys = [k for k, *_ in primary_files]
A = ad.concat(
    {k: adatas[k] for k in keys},
    join="inner",          # common genes across all 9
    label="dataset_concat",  # safety label; we already have 'dataset' in obs
    merge="unique",
)
print(f"Concatenated shape: {A.shape}")
print(f"Common genes after inner join: {A.n_vars}")

# Free memory
del adatas

# Sanity: counts layer must exist post-concat
print(f"Layers: {list(A.layers.keys())}")
assert "counts" in A.layers, "Missing 'counts' layer after concat"

# Ensure counts is sparse integer
counts = A.layers["counts"]
if not sp.issparse(counts):
    counts = sp.csr_matrix(counts)
    A.layers["counts"] = counts
print(f"counts: type={type(counts).__name__}, dtype={counts.dtype}, nnz={counts.nnz}")

# Convert string columns to plain object before write/HVG (pandas 3.x compat)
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

A.obs = fix_df(A.obs)
A.var = fix_df(A.var)

print(f"\nDataset cell counts in concat:")
print(A.obs["dataset"].value_counts())
print(f"\nPlatform breakdown:")
print(A.obs["Platform"].value_counts())
print(f"\nEtiology breakdown:")
print(A.obs["Etiology"].value_counts())

# -------- HVG: batch-aware, seurat_v3, on raw counts --------
# loess regression in seurat_v3 needs enough cells per batch to converge.
# Datasets with <1000 cells (GSE129933=360) are excluded from the HVG-selection
# batch list; the resulting HVG gene list is then applied to ALL 9 datasets.
MIN_CELLS_FOR_BATCH_HVG = 1000
batch_sizes = A.obs["dataset"].value_counts()
hvg_batches = batch_sizes[batch_sizes >= MIN_CELLS_FOR_BATCH_HVG].index.tolist()
hvg_excluded = batch_sizes[batch_sizes < MIN_CELLS_FOR_BATCH_HVG].index.tolist()
print(f"\nBatches included in HVG selection (n_cells >= {MIN_CELLS_FOR_BATCH_HVG}): {hvg_batches}")
print(f"Batches excluded from HVG batch_key (too small): {hvg_excluded}")

# Run HVG on the subset, then propagate the result back to the full AnnData
A_for_hvg = A[A.obs["dataset"].isin(hvg_batches), :].copy()
print(f"\nRunning HVG (seurat_v3, n_top_genes=3000, batch_key='dataset', layer='counts') on subset {A_for_hvg.shape}...")
sc.pp.highly_variable_genes(
    A_for_hvg,
    flavor="seurat_v3",
    n_top_genes=3000,
    batch_key="dataset",
    layer="counts",
)

# Copy HVG flags back to the full AnnData
A.var["highly_variable"] = A_for_hvg.var["highly_variable"].reindex(A.var_names).fillna(False).astype(bool)
for col in ["means", "variances", "variances_norm", "highly_variable_rank", "highly_variable_nbatches", "highly_variable_intersection"]:
    if col in A_for_hvg.var.columns:
        A.var[col] = A_for_hvg.var[col].reindex(A.var_names)

del A_for_hvg
n_hvg = int(A.var["highly_variable"].sum())
print(f"HVGs flagged: {n_hvg} (applied to all 9 datasets)")

# Save HVG list
hvg_df = A.var[A.var["highly_variable"]].copy()
hvg_df.to_csv(OUT_DIR / "hvg_list.csv")
print(f"HVG list saved: {OUT_DIR / 'hvg_list.csv'}")

# -------- PCA on log-normalized X subset to HVGs --------
print(f"\nRunning PCA on log-normalized HVG matrix...")
sc.tl.pca(A, n_comps=50, use_highly_variable=True, svd_solver="arpack", random_state=42)
print(f"PCA done. X_pca shape: {A.obsm['X_pca'].shape}")

# -------- Neighbors + UMAP --------
print(f"\nRunning neighbors graph + UMAP...")
sc.pp.neighbors(A, n_neighbors=15, n_pcs=50, random_state=42)
sc.tl.umap(A, random_state=42)
print(f"UMAP done. X_umap shape: {A.obsm['X_umap'].shape}")

# -------- Plots --------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

print(f"\nGenerating sanity plots...")
sc.settings.figdir = OUT_DIR
sc.pl.umap(A, color="dataset",  legend_loc="right margin", save="_by_dataset.png", show=False, frameon=False, title="Pre-integration UMAP by dataset")
sc.pl.umap(A, color="Platform", legend_loc="right margin", save="_by_platform.png", show=False, frameon=False, title="Pre-integration UMAP by Platform")
sc.pl.umap(A, color="Etiology", legend_loc="right margin", save="_by_etiology.png", show=False, frameon=False, title="Pre-integration UMAP by Etiology")

# Rename scanpy-generated filenames to our expected names
for src, dst in [("umap_by_dataset.png", "sanity_umap_by_dataset.png"),
                 ("umap_by_platform.png", "sanity_umap_by_platform.png"),
                 ("umap_by_etiology.png", "sanity_umap_by_etiology.png")]:
    s = OUT_DIR / src; d = OUT_DIR / dst
    if s.exists():
        s.rename(d)

# -------- Save AnnData --------
out_h5 = OUT_DIR / "atlas_primary_9_concat_hvg_pca.h5ad"
print(f"\nSaving concatenated AnnData to {out_h5} ...")
A.obs = fix_df(A.obs); A.var = fix_df(A.var)
A.write_h5ad(out_h5)
print(f"Saved: {out_h5}")

print("\n========== SUMMARY ==========")
print(f"Total cells (primary atlas): {A.n_obs}")
print(f"Common genes (inner join): {A.n_vars}")
print(f"HVGs (batch-aware, n_top=3000): {n_hvg}")
print(f"PCA components: 50")
print(f"Outputs in: {OUT_DIR}")
print("\nDONE.")
