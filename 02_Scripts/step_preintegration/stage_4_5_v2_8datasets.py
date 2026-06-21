"""
Stage 4.5 v2 — Pre-integration prep on the 8 primary datasets.

GSE129933 (360 cells) excluded from the primary scVI integration on the grounds of:
  - 0.15% of total cells (negligible biological cost)
  - Smallest gene annotation (11,302) — dropped 9/12 critical markers from common gene set
  - 55.8% cells with <500 raw UMIs (low-quality)
  - HVG loess fit failed (singular variance estimation at n=360)
GSE129933 will be re-introduced as a reference-mapping validation cohort via scArches
onto the frozen scVI model in Stage 5.5.

Tasks:
  1. Concatenate 8 primary datasets via inner-join on genes
  2. HVG selection: seurat_v3, n_top_genes=3000, batch_key='dataset', layer='counts'
     (all 8 batches >=1000 cells, so no batch exclusion needed)
  3. PCA on log-normalized X subset to HVGs
  4. UMAP on PCA embedding
  5. Plots colored by dataset / Platform / Etiology
  6. Save concatenated AnnData

Outputs:
  - 05_Outputs/pre_integration/atlas_primary_8_concat_hvg_pca.h5ad
  - 05_Outputs/pre_integration/hvg_list.csv
  - 05_Outputs/pre_integration/sanity_umap_by_{dataset,platform,etiology}.png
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

# 8 primary datasets (GSE129933 excluded)
primary_files = [
    ("GSE112271", "GSE112271_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE124395", "GSE124395_metadata_fixed.h5ad", "mCEL-Seq2", "Healthy"),
    ("GSE136103", "GSE136103_metadata_fixed.h5ad", "10x", "Healthy"),
    ("GSE140228", "GSE140228_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE149614", "GSE149614_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE151530", "GSE151530_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE156625", "GSE156625_metadata_fixed.h5ad", "10x",       "HBV-HCC"),
    ("GSE282701", "GSE282701_metadata_fixed.h5ad", "SeekOne",   "HBV-HCC"),
]

print(f"\nLoading {len(primary_files)} primary datasets (GSE129933 excluded — reserved for reference-mapping)...")
adatas = {}
for ds, fname, platform, etiology in primary_files:
    p = IN_DIR / fname
    a = ad.read_h5ad(p)
    a.obs["dataset"]  = ds
    a.obs["Platform"] = platform
    a.obs["Etiology"] = etiology
    a.obs["batch_id"] = ds
    a.var_names = pd.Index([str(g) for g in a.var_names], dtype=object)
    a.obs_names = pd.Index([f"{ds}_{b}" for b in a.obs_names], dtype=object)
    print(f"  {ds}: {a.shape}, platform={platform}, etiology={etiology}")
    adatas[ds] = a

print(f"\nConcatenating with inner gene join...")
keys = [k for k, *_ in primary_files]
A = ad.concat(
    {k: adatas[k] for k in keys},
    join="inner",
    label="dataset_concat",
    merge="unique",
)
print(f"Concatenated shape: {A.shape}")
print(f"Common genes after inner join: {A.n_vars}")
del adatas

# Ensure counts sparse int
assert "counts" in A.layers
counts = A.layers["counts"]
if not sp.issparse(counts):
    counts = sp.csr_matrix(counts)
    A.layers["counts"] = counts
print(f"counts: type={type(counts).__name__}, dtype={counts.dtype}, nnz={counts.nnz}")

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

print(f"\nDataset cell counts:\n{A.obs['dataset'].value_counts()}")
print(f"\nPlatform:\n{A.obs['Platform'].value_counts()}")
print(f"\nEtiology:\n{A.obs['Etiology'].value_counts()}")

# Verify all batches are large enough for seurat_v3 loess
batch_sizes = A.obs["dataset"].value_counts()
print(f"\nSmallest batch: {batch_sizes.idxmin()} = {batch_sizes.min()} cells (must be >=1000)")
assert batch_sizes.min() >= 1000, "Some batch is too small for batch-aware seurat_v3 HVG"

# -------- HVG: batch-aware, seurat_v3 — all 8 batches included --------
print(f"\nRunning HVG (seurat_v3, n_top_genes=3000, batch_key='dataset', layer='counts') on all 8 batches...")
sc.pp.highly_variable_genes(
    A,
    flavor="seurat_v3",
    n_top_genes=3000,
    batch_key="dataset",
    layer="counts",
)
n_hvg = int(A.var["highly_variable"].sum())
print(f"HVGs flagged: {n_hvg}")

# Save HVG list
hvg_df = A.var[A.var["highly_variable"]].copy()
hvg_df.to_csv(OUT_DIR / "hvg_list.csv")
print(f"HVG list saved.")

# Key marker recovery check
key_markers = ["FOXP3", "AFP", "MKI67", "IL2RA", "PECAM1", "CD5L", "TIMD4", "FCER1A", "LAMP3", "IL3RA", "IGHG1", "JCHAIN"]
print(f"\nKey marker presence in 8-dataset common gene set:")
gset = set(A.var_names)
for m in key_markers:
    in_set = m in gset
    is_hvg = m in set(A.var_names[A.var["highly_variable"]]) if in_set else False
    flag = "✓" if in_set else "—"
    hvg_flag = " (HVG)" if is_hvg else (" (present, not HVG)" if in_set else "")
    print(f"  {m}: {flag}{hvg_flag}")

# -------- PCA --------
print(f"\nRunning PCA on log-normalized HVG matrix...")
sc.tl.pca(A, n_comps=50, mask_var="highly_variable", svd_solver="arpack", random_state=42)
print(f"PCA done. X_pca shape: {A.obsm['X_pca'].shape}")

# -------- UMAP --------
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
sc.pl.umap(A, color="dataset",  legend_loc="right margin", save="_by_dataset.png", show=False, frameon=False, title="Pre-integration UMAP by dataset (8 datasets)")
sc.pl.umap(A, color="Platform", legend_loc="right margin", save="_by_platform.png", show=False, frameon=False, title="Pre-integration UMAP by Platform (8 datasets)")
sc.pl.umap(A, color="Etiology", legend_loc="right margin", save="_by_etiology.png", show=False, frameon=False, title="Pre-integration UMAP by Etiology (8 datasets)")

for src, dst in [("umap_by_dataset.png", "sanity_umap_by_dataset.png"),
                 ("umap_by_platform.png", "sanity_umap_by_platform.png"),
                 ("umap_by_etiology.png", "sanity_umap_by_etiology.png")]:
    s = OUT_DIR / src; d = OUT_DIR / dst
    if s.exists():
        s.rename(d)

# -------- Save --------
out_h5 = OUT_DIR / "atlas_primary_8_concat_hvg_pca.h5ad"
print(f"\nSaving concatenated AnnData to {out_h5} ...")
A.obs = fix_df(A.obs); A.var = fix_df(A.var)
A.write_h5ad(out_h5)
print(f"Saved: {out_h5}")

print(f"\n========== SUMMARY ==========")
print(f"Total cells (8-dataset primary atlas): {A.n_obs}")
print(f"Common genes (inner join): {A.n_vars}")
print(f"HVGs (batch-aware, n_top=3000): {n_hvg}")
print(f"PCA components: 50")
print(f"Outputs in: {OUT_DIR}")
print(f"\nDONE.")
