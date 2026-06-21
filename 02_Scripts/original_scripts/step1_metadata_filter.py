"""
STEP 1 — Metadata-Only Filtering
Loads only metadata files, prints all kept/dropped patients,
saves filtered barcode lists. NO count matrices touched yet.
"""
import pandas as pd
import numpy as np
from pathlib import Path

BASE_DIR = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
DATASETS = BASE_DIR / "01_Datasets"
OUTPUT = BASE_DIR / "05_Outputs" / "filtering_barcodes"
OUTPUT.mkdir(parents=True, exist_ok=True)

all_results = {}

# ════════════════════════════════════════════════
# 1. GSE151530 — Keep 5 HBV patients
# ════════════════════════════════════════════════
print("=" * 70)
print("1. GSE151530 | Ma 2021 | HBV patient subset")
print("=" * 70)

meta = pd.read_csv(
    DATASETS / "SC-HCC-GSE151530" / "GSE151530_Info.txt.gz", sep="\t"
)

# Etiology per patient from paper Table S1
etiology = {
    "H08": "HCV", "H18": "HCV", "H21": "None", "H23": "Fatty liver",
    "H28": "HCV", "H30": "HCV", "H34": "HCV", "H37": "HCV",
    "H38": "None", "H41": "HCV", "H43": "HBV", "H49": "HCV",
    "H54": "HBV", "H55": "None", "H58": "None", "H62": "HCV",
    "H63": "HBV", "H65": "HCV", "H68": "HBV", "H70": "None",
    "H72": "Fatty liver", "H73": "HBV_HDV", "H74": "HCV",
    "H75": "HCV", "H77": "HCV",
    "C25": "iCCA", "C26": "iCCA", "C29": "iCCA", "C35": "iCCA",
    "C39": "iCCA", "C42": "iCCA", "C46": "iCCA", "C52": "iCCA",
    "C56": "iCCA", "C60": "iCCA", "C66": "iCCA", "C76": "iCCA"
}

meta["PatientBase"] = meta["Sample"].str.replace(r'[a-z]$', '', regex=True)
meta["Etiology"] = meta["PatientBase"].map(etiology)
HBV_PATIENTS_151530 = ["H43", "H54", "H63", "H68", "H73"]

print(f"Total cells loaded: {len(meta)}")
print(f"Total unique patients: {meta['PatientBase'].nunique()}")
print()

# Per-etiology table
et_tbl = meta.groupby(["Etiology", "PatientBase"]).size().unstack(fill_value=0)
print("--- Cells per patient ---")
print(et_tbl.to_string())
print()

keep_mask_151530 = meta["PatientBase"].isin(HBV_PATIENTS_151530)
dropped = meta[~keep_mask_151530]["Etiology"].value_counts()

print(f"KEEP: {keep_mask_151530.sum()} cells from {HBV_PATIENTS_151530}")
print(f"DROP: {len(meta) - keep_mask_151530.sum()} cells")
for et, ct in dropped.items():
    print(f"  - {et}: {ct} cells")
print()

# Save barcodes to keep
barcodes_keep = meta[keep_mask_151530][["Cell", "Sample"]].copy()
barcodes_keep.to_csv(OUTPUT / "GSE151530_keep_barcodes.csv", index=False)
print(f"Barcodes saved: {OUTPUT / 'GSE151530_keep_barcodes.csv'}")

all_results["GSE151530"] = {
    "before": len(meta),
    "after": keep_mask_151530.sum(),
    "kept": HBV_PATIENTS_151530,
    "barcodes_file": str(OUTPUT / "GSE151530_keep_barcodes.csv")
}
print()

# ════════════════════════════════════════════════
# 2. GSE149614 — Keep virus == "HBV"
# ════════════════════════════════════════════════
print("=" * 70)
print("2. GSE149614 | Lu 2022 | HBV+ subset")
print("=" * 70)

meta = pd.read_csv(
    DATASETS / "SC-HCC-GSE149614" / "GSE149614_HCC.metadata.updated.txt.gz",
    sep="\t"
)
meta.columns = meta.columns.str.strip()

print(f"Total cells loaded: {len(meta)}")
print()

# Parse virus status
virus_null_count = meta["virus"].isna().sum()
print(f"virus column - HBV: {(meta['virus'] == 'HBV').sum()}, "
      f"HCV: {(meta['virus'] == 'HCV').sum()}, "
      f"NaN: {virus_null_count}")

# Per-patient table
pt_virus = meta.groupby(["patient", "virus"]).size().unstack(fill_value=0)
# If virus is NaN, it appears as a column name NaN
# Let me handle this
print("\n--- Cells per patient ---")
for pid in sorted(meta["patient"].unique()):
    sub = meta[meta["patient"] == pid]
    counts = sub["virus"].value_counts(dropna=False)
    print(f"  {pid}: ", end="")
    for v, c in counts.items():
        label = v if pd.notna(v) else "NaN"
        print(f"{label}={c} ", end="")
    print()

keep_mask_149614 = meta["virus"] == "HBV"
print(f"\nKEEP: {keep_mask_149614.sum()} cells from "
      f"{sorted(meta[keep_mask_149614]['patient'].unique())}")
print(f"DROP: {(~keep_mask_149614).sum()} cells")

# Save barcodes
barcodes_keep = meta[keep_mask_149614][["Cell", "patient", "virus", "site"]].copy()
barcodes_keep.to_csv(OUTPUT / "GSE149614_keep_barcodes.csv", index=False)
print(f"Barcodes saved: {OUTPUT / 'GSE149614_keep_barcodes.csv'}")

all_results["GSE149614"] = {
    "before": len(meta),
    "after": keep_mask_149614.sum(),
    "kept": sorted(meta[keep_mask_149614]["patient"].unique()),
    "barcodes_file": str(OUTPUT / "GSE149614_keep_barcodes.csv")
}
print()

# ════════════════════════════════════════════════
# 3. GSE140228 Droplet — Keep Histology == "HCC"
# ════════════════════════════════════════════════
print("=" * 70)
print("3. GSE140228 Droplet | Zhang 2019 | HCC only (all are HBV+)")
print("=" * 70)

meta = pd.read_csv(
    DATASETS / "SC-HCC-GSE140228" / "GSE140228_UMI_counts_Droplet_cellinfo.tsv.gz",
    sep="\t"
)

print(f"Total cells loaded: {len(meta)}")
print(f"Histology values: {meta['Histology'].value_counts().to_dict()}")

print("\n--- Cells per donor ---")
dh = meta.groupby(["Donor", "Histology"]).size().unstack(fill_value=0)
print(dh.to_string())

# Note: all 5 donors are HBV+ confirmed from paper Table S1
keep_mask_140228 = meta["Histology"] == "HCC"
print(f"\nKEEP: {keep_mask_140228.sum()} cells (HCC only, all HBV+)")
print(f"  Donors: {sorted(meta[keep_mask_140228]['Donor'].unique())}")
print(f"DROP: {(~keep_mask_140228).sum()} cells (ICC donor DSD15)")

# Save barcodes
barcodes_keep = meta[keep_mask_140228][["Barcode", "Donor", "Tissue", "Histology"]].copy()
barcodes_keep.to_csv(OUTPUT / "GSE140228_keep_barcodes.csv", index=False)
print(f"Barcodes saved: {OUTPUT / 'GSE140228_keep_barcodes.csv'}")

all_results["GSE140228"] = {
    "before": len(meta),
    "after": keep_mask_140228.sum(),
    "kept": sorted(meta[keep_mask_140228]["Donor"].unique()),
    "barcodes_file": str(OUTPUT / "GSE140228_keep_barcodes.csv")
}
print()

# ════════════════════════════════════════════════
# 4. GSE156625 H5AD — Keep ViralvsNonViral == 1
# ════════════════════════════════════════════════
print("=" * 70)
print("4. GSE156625 | Sharma 2020 | Viral (HBV+) subset")
print("=" * 70)

import h5py

f = h5py.File(str(DATASETS / "SC-HCC-GSE156625" / "GSE156625_HCCscanpyobj.h5ad"), "r")
obs = f["obs"]
barcodes_h5 = [b.decode() for b in obs["index"][:]]
viral = obs["ViralvsNonViral"][:]
patient_ids = obs["patient_id"][:]

total_cells = len(barcodes_h5)
viral_mask = viral == 1

print(f"Total cells in H5AD: {total_cells}")
print(f"ViralvsNonViral=1 (HBV+): {viral_mask.sum()} cells")
print(f"ViralvsNonViral=0 (non-viral): {(~viral_mask).sum()} cells")

# Patient-level mapping from paper ST1A
st1a = {
    1: "P1+", 2: "P2+", 3: "P3+", 4: "P4+", 5: "P5-",
    6: "P6-", 7: "P7+", 8: "P8-", 9: "P9+", 10: "P10+",
    11: "P11+", 12: "P13-", 13: "P12-", 14: "P14+", 15: "P15-"
}

print("\n--- Per-patient viral status ---")
for pid in sorted(set(patient_ids)):
    mask = patient_ids == pid
    n_viral = viral[mask].sum()
    n_total = mask.sum()
    label = st1a.get(pid, f"ID{pid}")
    print(f"  patient_id={pid} ({label}): {n_viral}/{n_total} viral")

# The patient_id mapping might have additional IDs beyond 1-15 (fetal samples etc)
# The H5AD filename says "HCCscanpyobj" = human HCC only, so fetal/mouse should be excluded already
assert viral_mask.sum() > 0, "No viral cells found — check H5AD structure!"

# Save barcodes
keep_barcodes_h5 = [b for b, v in zip(barcodes_h5, viral_mask) if v]
pd.DataFrame({"barcode": keep_barcodes_h5}).to_csv(
    OUTPUT / "GSE156625_keep_barcodes.csv", index=False
)
print(f"\nKEEP: {len(keep_barcodes_h5)} cells (HBV+)")
print(f"Barcodes saved: {OUTPUT / 'GSE156625_keep_barcodes.csv'}")

all_results["GSE156625"] = {
    "before": total_cells,
    "after": viral_mask.sum(),
    "kept": f"{viral_mask.sum()} cells (ViralvsNonViral=1)",
    "barcodes_file": str(OUTPUT / "GSE156625_keep_barcodes.csv")
}
f.close()
print()

# ════════════════════════════════════════════════
# 5. GSE129933 — Keep Non-Diseased only
# ════════════════════════════════════════════════
print("=" * 70)
print("5. GSE129933 | Tamburini 2019 | Healthy (Non-Diseased) only")
print("=" * 70)

meta = pd.read_csv(
    DATASETS / "SC-HL-GSE129933" / "GSE129933_cell_metadata.tsv.gz",
    sep="\t"
)

print(f"Total cells loaded: {len(meta)}")
print(f"Disease groups: {meta['group'].value_counts().to_dict()}")

print("\n--- Cells per group per cluster ---")
print(meta.groupby("group").size().to_string())

keep_mask_129933 = meta["group"] == "Non-Diseased"
print(f"\nKEEP: {keep_mask_129933.sum()} cells (Non-Diseased)")
print(f"DROP: {(~keep_mask_129933).sum()} cells (HCV + NASH)")

# Save barcodes
barcodes_keep = meta[keep_mask_129933][["cell", "group", "cluster", "cell.cycle"]].copy()
barcodes_keep.to_csv(OUTPUT / "GSE129933_keep_barcodes.csv", index=False)
print(f"Barcodes saved: {OUTPUT / 'GSE129933_keep_barcodes.csv'}")

all_results["GSE129933"] = {
    "before": len(meta),
    "after": keep_mask_129933.sum(),
    "kept": [f"{keep_mask_129933.sum()} cells (Non-Diseased)"],
    "barcodes_file": str(OUTPUT / "GSE129933_keep_barcodes.csv")
}
print()

# ════════════════════════════════════════════════
# 6. GSE136103 — No metadata filtering needed (exclude mouse at file level)
# ════════════════════════════════════════════════
print("=" * 70)
print("6. GSE136103 | Ramachandran 2019 | Human-only filtering")
print("=" * 70)
print("Mouse samples to exclude at file-loading stage:")
print("  GSM4041174 (mouse_healthy)")
print("  GSM4041175 (mouse_fibrotic)")
print("No metadata-level filtering needed — mouse GSMs are separate files.")
print()

all_results["GSE136103"] = {
    "before": "~100,000 (incl. mouse)",
    "after": "~80,000 (human only)",
    "kept": ["24 human GSMs"],
    "barcodes_file": "N/A — filter at file-loading level"
}

# ════════════════════════════════════════════════
# SUMMARY
# ════════════════════════════════════════════════
print("=" * 70)
print("FILTERING SUMMARY — All Datasets")
print("=" * 70)
summary_rows = []
for ds, res in all_results.items():
    summary_rows.append({
        "Dataset": ds,
        "Before": res["before"],
        "After": res["after"],
        "Kept": ", ".join(str(k) for k in res["kept"][:5]) + ("..." if len(res["kept"]) > 5 else "")
    })
summary_df = pd.DataFrame(summary_rows)
print(summary_df.to_string(index=False))

print(f"\nBarcode files saved to: {OUTPUT}/")
print("\n✅ Step 1 complete. Review the tables above.")
print("If everything looks correct, proceed to Step 2 (apply to count matrices).")
