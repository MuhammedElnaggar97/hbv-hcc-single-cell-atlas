"""
Remap doublet_class labels in 8 R-written h5ad files where zellkonverter
converted the original "singlet"/"doublet" factor levels to "1"/"2".

Mapping (based on alphabetical factor levels):
  "1" -> "singlet"
  "2" -> "doublet"

All other labels (skipped_too_small, not_applicable_smartseq2, ambiguous) are kept.
GSE112271 (already clean) and GSE136103 (only has not_applicable_smartseq2) are skipped.
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
import shutil
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
D = BASE / "05_Outputs/doublet_labeled"

# Files that need remapping (8 of 10)
to_fix = [
    "GSE124395_metadata_fixed.h5ad",
    "GSE129933_metadata_fixed.h5ad",
    "GSE140228_metadata_fixed.h5ad",
    "GSE149614_metadata_fixed.h5ad",
    "GSE151530_metadata_fixed.h5ad",
    "GSE156625_metadata_fixed.h5ad",
    "GSE282701_metadata_fixed.h5ad",
    "GSE282701_nonB_HCC.h5ad",
]

mapping = {"1": "singlet", "2": "doublet"}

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

for fname in to_fix:
    fpath = D / fname
    print(f"\n=== {fname} ===")
    a = ad.read_h5ad(fpath)
    print(f"  Shape: {a.shape}")

    before = a.obs["doublet_class"].value_counts(dropna=False).to_dict()
    print(f"  Before: {before}")

    # Remap
    new_vals = []
    for v in a.obs["doublet_class"].astype(object):
        if pd.isna(v) or v is None:
            new_vals.append(None)
        else:
            new_vals.append(mapping.get(str(v), str(v)))
    a.obs["doublet_class"] = pd.Categorical(new_vals)

    after = a.obs["doublet_class"].value_counts(dropna=False).to_dict()
    print(f"  After:  {after}")

    # Clean string types and write back
    a.obs = fix_df(a.obs)
    a.var = fix_df(a.var)

    # Backup first (just once)
    bkp = D / f"{fpath.stem}_backup_pre_remap.h5ad"
    if not bkp.exists():
        shutil.copy(fpath, bkp)
        print(f"  Backup: {bkp.name}")

    a.write_h5ad(fpath)
    print(f"  Saved.")

print("\n========== Verifying all files ==========")
for fname in to_fix + ["GSE112271_metadata_fixed.h5ad", "GSE136103_metadata_fixed.h5ad"]:
    fpath = D / fname
    a = ad.read_h5ad(fpath)
    vc = a.obs["doublet_class"].value_counts(dropna=False).to_dict()
    print(f"{fname}: {vc}")

print("\nDONE.")
