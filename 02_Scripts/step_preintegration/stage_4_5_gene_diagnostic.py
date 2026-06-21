"""
Per-dataset gene presence diagnostic — find which datasets are causing the
inner-join to drop key markers like FOXP3, AFP, MKI67, etc.
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_DIR = BASE / "05_Outputs/normalized"

primary_files = [
    ("GSE112271", "GSE112271_metadata_fixed.h5ad"),
    ("GSE124395", "GSE124395_metadata_fixed.h5ad"),
    ("GSE129933", "GSE129933_metadata_fixed.h5ad"),
    ("GSE136103", "GSE136103_metadata_fixed.h5ad"),
    ("GSE140228", "GSE140228_metadata_fixed.h5ad"),
    ("GSE149614", "GSE149614_metadata_fixed.h5ad"),
    ("GSE151530", "GSE151530_metadata_fixed.h5ad"),
    ("GSE156625", "GSE156625_metadata_fixed.h5ad"),
    ("GSE282701", "GSE282701_metadata_fixed.h5ad"),
]

missing_markers = ['AFP', 'CD5L', 'FCER1A', 'FOXP3', 'IGHG1', 'IL2RA', 'IL3RA', 'JCHAIN', 'LAMP3', 'MKI67', 'PECAM1', 'TIMD4']

# Build presence table
rows = {}
gene_counts = {}

for ds, fname in primary_files:
    a = ad.read_h5ad(IN_DIR / fname, backed='r')
    var_set = set(a.var_names)
    rows[ds] = {m: ("YES" if m in var_set else "—") for m in missing_markers}
    gene_counts[ds] = len(var_set)
    a.file.close()
    del a

df = pd.DataFrame(rows, index=missing_markers)
print("Per-dataset presence of 12 missing markers:")
print(df.to_string())

print("\nTotal genes per dataset:")
for ds in primary_files:
    print(f"  {ds[0]}: {gene_counts[ds[0]]}")

# How many datasets contain each missing marker?
print("\nNumber of datasets containing each missing marker:")
for m in missing_markers:
    count = sum(1 for ds, _ in primary_files if rows[ds][m] == "YES")
    print(f"  {m}: {count}/9 datasets")

# Identify datasets responsible for the inner-join losses
print("\nWhich datasets are MISSING each marker (the bottleneck):")
for m in missing_markers:
    missing_in = [ds for ds, _ in primary_files if rows[ds][m] == "—"]
    if missing_in:
        print(f"  {m} missing in: {missing_in}")
