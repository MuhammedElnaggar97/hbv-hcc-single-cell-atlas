"""
Stage 4: Per-dataset library-size normalization + log1p for all 10 filtered datasets.

Pipeline per file:
  1. Load filtered h5ad
  2. Sanity check: locate raw integer counts (either in .X or .layers["counts"])
     - If .X is already log-normalized (floats < ~10), abort and report
  3. Move raw counts to .layers["counts"] (idempotent if already there)
  4. Set .X = raw counts (copy), then normalize_total(target_sum=1e4) + log1p in place on .X
  5. Verify: .layers["counts"] unchanged (still int); .X is log-normalized (max ~9-12)
  6. Save to 05_Outputs/normalized/

Outputs:
  - 05_Outputs/normalized/*.h5ad — 10 normalized files (X = log1p, layers['counts'] = raw int)
  - 05_Outputs/normalized/normalization_log.csv — per-dataset before/after stats

Defensible choices (for Methods section):
  - target_sum = 1e4   — scanpy/scVI standard, comparable to all published atlases
  - log1p natural log  — scanpy default, used by Heumos 2023 reference pipeline
  - Per-cell (not per-batch / per-gene) — each cell's normalization depends only on
    its own library size, so per-dataset vs pooled gives identical results.
  - Raw counts preserved verbatim in .layers["counts"] — REQUIRED by scVI for integration.
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_DIR  = BASE / "05_Outputs/doublet_filtered"
OUT_DIR = BASE / "05_Outputs/normalized"
OUT_DIR.mkdir(exist_ok=True)

TARGET_SUM = 1e4

files = [
    "GSE112271_metadata_fixed.h5ad",
    "GSE124395_metadata_fixed.h5ad",
    "GSE129933_metadata_fixed.h5ad",
    "GSE136103_metadata_fixed.h5ad",
    "GSE140228_metadata_fixed.h5ad",
    "GSE149614_metadata_fixed.h5ad",
    "GSE151530_metadata_fixed.h5ad",
    "GSE156625_metadata_fixed.h5ad",
    "GSE282701_metadata_fixed.h5ad",
    "GSE282701_nonB_HCC.h5ad",
]

def is_integer_matrix(M):
    """True if all entries are non-negative integers (raw counts)."""
    if sp.issparse(M):
        data = M.data
    else:
        data = np.asarray(M).ravel()
    if data.size == 0:
        return True
    sample = data[:min(50000, data.size)]
    if np.any(sample < 0):
        return False
    return np.all(sample == np.floor(sample))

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

log_rows = []

for fname in files:
    dataset = fname.replace("_metadata_fixed.h5ad", "").replace(".h5ad", "")
    print(f"\n=== {dataset} ===")
    in_path  = IN_DIR / fname
    out_path = OUT_DIR / fname

    a = ad.read_h5ad(in_path)
    print(f"  Shape: {a.shape}")
    print(f"  Layers: {list(a.layers.keys())}")
    print(f"  X dtype: {a.X.dtype}, type: {type(a.X).__name__}")

    # ----- Step 1: locate raw counts -----
    raw_source = None
    if "counts" in a.layers:
        if is_integer_matrix(a.layers["counts"]):
            raw_source = "layers['counts']"
            raw = a.layers["counts"]
        else:
            print("  [WARN] layers['counts'] exists but is not integer — checking X")
    if raw_source is None:
        if is_integer_matrix(a.X):
            raw_source = "X"
            raw = a.X
        else:
            print(f"  [ABORT] Neither .X nor .layers['counts'] contains raw integer counts.")
            print(f"          X sample: min={a.X.data[:100].min() if sp.issparse(a.X) else 'n/a'}, max={a.X.data[:100].max() if sp.issparse(a.X) else 'n/a'}")
            raise SystemExit(f"Cannot normalize {dataset}: raw counts not found")
    print(f"  Raw counts located in: {raw_source}")

    # ----- Step 2: stats on raw counts (before) -----
    if sp.issparse(raw):
        cell_totals_before = np.asarray(raw.sum(axis=1)).ravel()
    else:
        cell_totals_before = raw.sum(axis=1)
    print(f"  Raw library sizes: median={np.median(cell_totals_before):.0f}, "
          f"mean={cell_totals_before.mean():.0f}, "
          f"min={cell_totals_before.min():.0f}, max={cell_totals_before.max():.0f}")

    # ----- Step 3: store raw in layers['counts'], copy to X -----
    # Ensure raw is in layers['counts']
    a.layers["counts"] = raw.copy() if sp.issparse(raw) else raw.copy()
    # Set X to a working copy of raw counts (cast to float32 for normalization)
    if sp.issparse(raw):
        a.X = raw.astype(np.float32).copy()
    else:
        a.X = raw.astype(np.float32).copy()

    # ----- Step 4: normalize + log1p -----
    print(f"  Normalizing to target_sum={TARGET_SUM:.0f} ...")
    sc.pp.normalize_total(a, target_sum=TARGET_SUM)
    print(f"  log1p ...")
    sc.pp.log1p(a)

    # ----- Step 5: verify -----
    # X stats
    if sp.issparse(a.X):
        x_data = a.X.data
        # Verify total after norm (pre-log) would have been ~target_sum — check via expm1 sum
        cell_totals_after = np.asarray(np.expm1(a.X).sum(axis=1)).ravel()
    else:
        x_data = a.X.ravel()
        cell_totals_after = np.expm1(a.X).sum(axis=1)
    print(f"  X (log-normalized): min={x_data.min():.3f}, max={x_data.max():.3f}, mean={x_data.mean():.3f}")
    print(f"  Reconstructed cell totals (expm1 sum): median={np.median(cell_totals_after):.1f} (target {TARGET_SUM:.0f})")

    # Verify layers['counts'] still raw integer
    if not is_integer_matrix(a.layers["counts"]):
        raise SystemExit(f"FATAL: layers['counts'] no longer integer after normalization — {dataset}")
    print(f"  layers['counts'] integrity: OK (still integer)")

    # ----- Step 6: clean strings and write -----
    a.obs = fix_df(a.obs)
    a.var = fix_df(a.var)
    a.write_h5ad(out_path)
    print(f"  Saved: {out_path.name}")

    log_rows.append({
        "dataset": dataset,
        "n_cells": a.n_obs,
        "n_genes": a.n_vars,
        "raw_counts_source": raw_source,
        "raw_lib_median": float(np.median(cell_totals_before)),
        "raw_lib_min": float(cell_totals_before.min()),
        "raw_lib_max": float(cell_totals_before.max()),
        "norm_X_max": float(x_data.max()),
        "norm_X_mean": float(x_data.mean()),
        "post_norm_total_median": float(np.median(cell_totals_after)),
        "target_sum": TARGET_SUM,
        "transform": "normalize_total + log1p",
        "status": "ok",
    })

log_df = pd.DataFrame(log_rows)
log_path = OUT_DIR / "normalization_log.csv"
log_df.to_csv(log_path, index=False)

print("\n\n========== SUMMARY ==========")
print(log_df.to_string(index=False))
print(f"\nLog saved: {log_path}")
print(f"All 10 normalized files in: {OUT_DIR}")
