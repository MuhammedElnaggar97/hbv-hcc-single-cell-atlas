"""
Step 3: Merge scDblFinder CSV results back into the AnnData object and save
the final labeled h5ad. Also update the project-wide doublet_summary.csv.
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_H5  = BASE / "05_Outputs/doublet_labeled/GSE112271_with_shards.h5ad"
RES_CSV = BASE / "05_Outputs/doublet_labeled/GSE112271_doublet_results.csv"
OUT_H5 = BASE / "05_Outputs/doublet_labeled/GSE112271_metadata_fixed.h5ad"
BKP    = BASE / "05_Outputs/doublet_labeled/GSE112271_metadata_fixed_backup_pre_clean_fix.h5ad"
SUMMARY_CSV = BASE / "05_Outputs/doublet_labeled/doublet_summary.csv"

print("Loading intermediate h5ad...")
a = ad.read_h5ad(IN_H5)
print(f"Shape: {a.shape}")

print("Loading results CSV...")
res = pd.read_csv(RES_CSV)
print(f"CSV rows: {len(res)}, columns: {list(res.columns)}")

# Align by barcode (obs_names)
res = res.set_index("barcode")
assert all(a.obs_names == res.index), "Barcode order mismatch between AnnData and CSV"

a.obs["doublet_score"] = res["doublet_score"].values
a.obs["doublet_class"] = pd.Categorical(res["doublet_class"].astype(object).values)

print("\nFinal doublet_class breakdown:")
print(a.obs["doublet_class"].value_counts(dropna=False))
print("\ndoublet_score stats:")
print(a.obs["doublet_score"].describe())

# Convert string columns to plain object dtype for safe writing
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
a.obs = fix_df(a.obs)
a.var = fix_df(a.var)

# Backup old labeled file (the corrupt one) then write clean version
import shutil
if OUT_H5.exists():
    shutil.copy(OUT_H5, BKP)
    print(f"Backup of (corrupt) labeled file -> {BKP}")

print(f"\nWriting final labeled h5ad to {OUT_H5}...")
a.write_h5ad(OUT_H5)
print("Done.")

# Update summary CSV
print("\nUpdating doublet_summary.csv...")
df = pd.read_csv(SUMMARY_CSV)
df = df[df["dataset"] != "GSE112271"].copy()

new_rows = []
for sh in ["Pt13.a","Pt13.b","Pt13.c","Pt14.a","Pt14.b","Pt14.c","Pt14.d"]:
    sub = res[res["shard"] == sh]
    n = len(sub)
    n_dbl = int((sub["doublet_class"] == "doublet").sum())
    pct = round(n_dbl/n*100, 2) if n > 0 else None
    new_rows.append({
        "dataset": "GSE112271", "sample": sh, "n_cells": n,
        "n_doublets": n_dbl, "pct_doublets": pct,
        "threshold": None, "status": "ok_per_shard"
    })

# Also include ambiguous as its own row
n_amb = int((res["shard"] == "ambiguous").sum())
if n_amb > 0:
    new_rows.append({
        "dataset": "GSE112271", "sample": "ambiguous", "n_cells": n_amb,
        "n_doublets": None, "pct_doublets": None,
        "threshold": None, "status": "ambiguous_excluded"
    })

df = pd.concat([df, pd.DataFrame(new_rows)], ignore_index=True)
df.to_csv(SUMMARY_CSV, index=False)
print(f"Updated. Final summary has {len(df)} rows.")
print("\nGSE112271 rows in summary:")
print(df[df["dataset"] == "GSE112271"].to_string(index=False))
