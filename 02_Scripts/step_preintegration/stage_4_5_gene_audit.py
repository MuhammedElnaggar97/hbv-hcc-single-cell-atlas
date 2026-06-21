"""
Pre-scVI gene harmonisation + integrity audit on the concatenated 9-dataset atlas.

Checks:
  1. Duplicate gene symbols in var_names
  2. Key marker genes present (hepatocyte, immune, stromal lineages)
  3. Per-dataset library size distribution in layers['counts']
  4. Cells with raw total UMI < 500 per dataset (low-count check, esp. SmartSeq2)
  5. Common-genes inner-join coverage report
  6. HVG set composition: how many of the top 3000 HVGs are key markers?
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
F = BASE / "05_Outputs/pre_integration/atlas_primary_9_concat_hvg_pca.h5ad"

print(f"Loading {F.name}...")
A = ad.read_h5ad(F)
print(f"Shape: {A.shape}")

# ============================================================
# 1. Duplicate gene symbols
# ============================================================
print("\n=== 1. Duplicate gene symbol check ===")
dups = A.var_names[A.var_names.duplicated()].tolist()
n_dup = A.var_names.duplicated().sum()
print(f"Total duplicate gene symbols: {n_dup}")
if n_dup > 0:
    print(f"First 20 duplicates: {dups[:20]}")
else:
    print("CLEAN — no duplicate gene symbols.")

# ============================================================
# 2. Key marker presence
# ============================================================
print("\n=== 2. Key marker presence in common gene set ===")
markers = {
    "Hepatocyte":        ["ALB", "AFP", "CYP3A4", "APOA1", "APOB", "TF", "TTR", "ARG1", "GLUL", "HNF4A"],
    "Cholangiocyte":     ["KRT19", "KRT7", "EPCAM", "SOX9", "CFTR"],
    "Endothelial":       ["PECAM1", "VWF", "CD34", "STAB2", "CLEC4G", "FCN3"],
    "Stellate/Fibroblast": ["ACTA2", "COL1A1", "COL3A1", "PDGFRB", "RGS5", "LUM"],
    "T cell / NK":       ["CD3D", "CD3E", "CD4", "CD8A", "CD8B", "GZMB", "GNLY", "NKG7", "KLRB1"],
    "T regulatory":      ["FOXP3", "IL2RA", "CTLA4", "TIGIT"],
    "Exhausted T":       ["TOX", "PDCD1", "LAG3", "HAVCR2", "TIGIT"],
    "B / Plasma":        ["MS4A1", "CD79A", "CD19", "JCHAIN", "MZB1", "IGHG1"],
    "Myeloid":           ["CD68", "CD163", "LYZ", "S100A8", "S100A9", "VCAN", "MARCO"],
    "Kupffer":           ["MARCO", "CD5L", "VSIG4", "TIMD4"],
    "Dendritic":         ["CLEC9A", "CLEC10A", "FCER1A", "CD1C", "LAMP3"],
    "pDC":               ["LILRA4", "IL3RA", "TCF4", "IRF7"],
    "Proliferation":     ["MKI67", "TOP2A", "PCNA"],
}

genes_set = set(A.var_names)
missing_all = []
for lineage, gs in markers.items():
    present = [g for g in gs if g in genes_set]
    missing = [g for g in gs if g not in genes_set]
    print(f"  {lineage:<22}: {len(present)}/{len(gs)} present", end="")
    if missing:
        print(f"  | missing: {missing}")
        missing_all.extend(missing)
    else:
        print(" ✓")
print(f"\nTotal markers missing from common gene set: {len(missing_all)}")
if missing_all:
    print(f"All missing: {sorted(set(missing_all))}")

# ============================================================
# 3. Per-dataset library size (raw counts)
# ============================================================
print("\n=== 3. Per-dataset raw library size (from layers['counts']) ===")
counts = A.layers["counts"]
if not sp.issparse(counts):
    counts = sp.csr_matrix(counts)
totals = np.asarray(counts.sum(axis=1)).ravel()
A.obs["raw_total_counts"] = totals

stats = (A.obs.groupby("dataset", observed=True)["raw_total_counts"]
           .describe()[["count", "min", "25%", "50%", "75%", "max"]]
           .rename(columns={"50%": "median"}))
print(stats.to_string())

# ============================================================
# 4. Low-count cells (<500 raw UMIs)
# ============================================================
print("\n=== 4. Low-count cells (<500 raw UMIs) per dataset ===")
low_thresh = 500
by_ds = A.obs.groupby("dataset", observed=True).apply(
    lambda x: pd.Series({
        "n_cells": len(x),
        "n_low_count": int((x["raw_total_counts"] < low_thresh).sum()),
        "pct_low_count": round((x["raw_total_counts"] < low_thresh).mean() * 100, 2),
    })
)
print(by_ds.to_string())

# Also check by platform (SmartSeq2 specifically)
print("\nBy platform:")
by_pf = A.obs.groupby("Platform", observed=True).apply(
    lambda x: pd.Series({
        "n_cells": len(x),
        "n_low_count": int((x["raw_total_counts"] < low_thresh).sum()),
        "pct_low_count": round((x["raw_total_counts"] < low_thresh).mean() * 100, 2),
    })
)
print(by_pf.to_string())

# ============================================================
# 5. HVG composition: are key markers in the HVG set?
# ============================================================
print("\n=== 5. Key markers in HVG (top 3000) ===")
hvg_set = set(A.var_names[A.var["highly_variable"]])
print(f"Total HVGs: {len(hvg_set)}")
for lineage, gs in markers.items():
    in_hvg = [g for g in gs if g in hvg_set]
    in_common = [g for g in gs if g in genes_set]
    if in_common:
        print(f"  {lineage:<22}: {len(in_hvg)}/{len(in_common)} of present markers are HVG: {in_hvg}")

# ============================================================
# 6. Summary
# ============================================================
print("\n=== 6. Verdict ===")
issues = []
if n_dup > 0:
    issues.append(f"{n_dup} duplicate gene symbols")
if len(missing_all) > len(markers) * 0.3:
    issues.append(f"{len(missing_all)} missing markers (>30% of curated list)")
overall_low_pct = (A.obs["raw_total_counts"] < low_thresh).mean() * 100
if overall_low_pct > 5:
    issues.append(f"{overall_low_pct:.1f}% cells have <500 raw UMIs")

if not issues:
    print("All checks passed — ready for scVI.")
else:
    print("Flags to review:")
    for i in issues:
        print(f"  - {i}")

# Save audit CSV
audit_path = BASE / "05_Outputs/pre_integration/gene_audit_report.csv"
report = {
    "n_cells": A.n_obs,
    "n_genes_common": A.n_vars,
    "n_duplicate_genes": int(n_dup),
    "n_hvg": int(A.var["highly_variable"].sum()),
    "n_missing_markers": len(missing_all),
    "missing_markers": ",".join(sorted(set(missing_all))) if missing_all else "",
    "pct_low_count_cells": float(overall_low_pct),
    "datasets": ",".join(sorted(A.obs["dataset"].unique())),
}
pd.DataFrame([report]).to_csv(audit_path, index=False)
print(f"\nAudit report saved: {audit_path}")
