"""
verify_filtering.py — Print patient/etiology tables BEFORE filtering
Shows exactly what will be kept vs dropped for each dataset.
Run this first, review the output, then we apply the filters.
"""
import pandas as pd
import numpy as np
from pathlib import Path

BASE_DIR = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
DATASETS = BASE_DIR / "01_Datasets"

print("=" * 80)
print("VERIFICATION: Patient/Etiology Summary Before Filtering")
print("=" * 80)

# ──────────────────────────────────────────────────
# 1. GSE151530 — Filter to HBV patients only
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("1. GSE151530 (Ma 2021) — HBV Patient Identification")
print("=" * 80)

meta151530 = pd.read_csv(
    DATASETS / "SC-HCC-GSE151530" / "GSE151530_Info.txt.gz",
    sep="\t"
)

# Build sample-to-etiology mapping from the paper's clinical table
# Source: components.md Table S1 (mmc1.pdf)
etiology_map_151530 = {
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

# Extract base patient ID (remove a/b/c suffixes)
meta151530["PatientBase"] = meta151530["Sample"].str.replace(r'[a-z]$', '', regex=True)
meta151530["Etiology"] = meta151530["PatientBase"].map(etiology_map_151530)

print(f"\nTotal cells: {len(meta151530)}")
print(f"Total samples (biopsies): {meta151530['Sample'].nunique()}")
print(f"Total patients: {meta151530['PatientBase'].nunique()}")

print("\n--- Cells by Etiology ---")
et_summary = meta151530.groupby("Etiology").agg(
    Cells=("Cell", "count"),
    Patients=("PatientBase", "nunique")
).sort_values("Cells", ascending=False)
print(et_summary.to_string())

print("\n--- HBV patients to KEEP ---")
hbv_patients = [p for p, e in etiology_map_151530.items() if "HBV" in str(e)]
print(f"Patient IDs: {hbv_patients}")
hbv_cells = meta151530[meta151530["PatientBase"].isin(hbv_patients)]
print(f"Total cells to keep: {len(hbv_cells)}")
print(f"Sample breakdown:")
print(hbv_cells.groupby("Sample").size().to_string())

# ──────────────────────────────────────────────────
# 2. GSE149614 — Filter to HBV+ patients
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("2. GSE149614 (Lu 2022) — HBV+ Patient Identification")
print("=" * 80)

meta149614 = pd.read_csv(
    DATASETS / "SC-HCC-GSE149614" / "GSE149614_HCC.metadata.updated.txt.gz",
    sep="\t"
)

print(f"\nTotal cells: {len(meta149614)}")
print("\n--- Cells by Virus Status ---")
print(meta149614["virus"].value_counts().to_string())

print("\n--- Patients by Virus Status ---")
pv = meta149614.groupby(["patient", "virus"]).size().unstack(fill_value=0)
print(pv.to_string())

hbv_cells_149614 = meta149614[meta149614["virus"] == "HBV"]
print(f"\nTotal HBV+ cells to keep: {len(hbv_cells_149614)}")
print(f"HBV patients: {sorted(hbv_cells_149614['patient'].unique())}")

# ──────────────────────────────────────────────────
# 3. GSE140228 Droplet — Exclude ICC (all donors are HBV+)
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("3. GSE140228 Droplet (Zhang 2019) — ICC Exclusion Check")
print("=" * 80)

meta140228 = pd.read_csv(
    DATASETS / "SC-HCC-GSE140228" / "GSE140228_UMI_counts_Droplet_cellinfo.tsv.gz",
    sep="\t"
)

print(f"\nTotal cells: {len(meta140228)}")
print(f"\n--- Cells by Histology ---")
print(meta140228["Histology"].value_counts().to_string())

print(f"\n--- Cells by Donor + Histology ---")
print(meta140228.groupby(["Donor", "Histology"]).size().to_string())

print("\nNOTE: All 5 droplet donors are HBV+ (confirmed from paper Table S1).")
print("      Only DSD15 has Histology=ICC — to be excluded.")
hcc_cells_140228 = meta140228[meta140228["Histology"] == "HCC"]
print(f"Total HCC cells to keep: {len(hcc_cells_140228)}")

# ──────────────────────────────────────────────────
# 4. GSE156625 — Filter to Viral (HBV+)
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("4. GSE156625 (Sharma 2020) — HBV+ Filtering")
print("=" * 80)

print("\nHBV status from paper Table ST1A:")
print(f"{'Patient':<10} {'HBV Status':<15} {'ViralvsNonViral':<20}")
st1a_data = {
    1: ("P1", "Pos"), 2: ("P2", "Pos"), 3: ("P3", "Pos"),
    4: ("P4", "Pos"), 5: ("P5", "Neg"), 6: ("P6", "Neg"),
    7: ("P7", "Pos"), 8: ("P8", "Neg"), 9: ("P9", "Pos"),
    10: ("P10", "Pos"), 11: ("P11", "Pos"),
    12: ("P13", "Neg"), 13: ("P12", "Neg"),
    14: ("P14", "Pos"), 15: ("P15", "Neg")
}
for pid, (pname, hbv) in st1a_data.items():
    viral_col = 1 if hbv == "Pos" else 0
    print(f"{pname:<10} {hbv:<15} {viral_col:<20}")

print("\nNOTE: The H5AD metadata has column 'ViralvsNonViral'")
print("      ViralvsNonViral = 1 → keep (HBV+)")
print("      ViralvsNonViral = 0 → drop (non-viral)")
print(f"      Estimated HBV+ cells: ~16,001")
print(f"      Estimated HBV- cells: ~57,588")

# ──────────────────────────────────────────────────
# 5. GSE129933 — Keep only Non-Diseased (Healthy)
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("5. GSE129933 (Tamburini 2019) — Healthy Donor Filtering")
print("=" * 80)

meta129933 = pd.read_csv(
    DATASETS / "SC-HL-GSE129933" / "GSE129933_cell_metadata.tsv.gz",
    sep="\t"
)

print(f"\nTotal cells: {len(meta129933)}")
print("\n--- Cells by Disease Group ---")
print(meta129933["group"].value_counts().to_string())

print("\n--- Cell types represented per group ---")
print(meta129933.groupby("group")["cluster"].value_counts().to_string())

healthy_129933 = meta129933[meta129933["group"] == "Non-Diseased"]
print(f"\nTotal healthy cells to keep: {len(healthy_129933)}")

# ──────────────────────────────────────────────────
# 6. GSE136103 — Exclude mouse samples
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("6. GSE136103 (Ramachandran 2019) — Mouse Exclusion")
print("=" * 80)

print("\nMouse samples to exclude:")
print("  GSM4041174 — mouse_healthy (CCl4-vehicle control)")
print("  GSM4041175 — mouse_fibrotic (CCl4-induced fibrosis)")
print("\nAll other GSMs are human — keep.")
print("Filter by: exclude filenames containing 'mouse' or GSM4041174/75.")

# ──────────────────────────────────────────────────
# 7. GSE151530 — Check Specific Sample Mapping
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("7. GSE151530 — Sample to Patient ID Cross-Reference")
print("=" * 80)
samples = meta151530[["S_ID", "Sample", "PatientBase", "Etiology"]].drop_duplicates().sort_values("S_ID")
print(samples.to_string(index=False))

# ──────────────────────────────────────────────────
# Summary
# ──────────────────────────────────────────────────
print("\n" + "=" * 80)
print("FINAL FILTERING SUMMARY")
print("=" * 80)

summary = pd.DataFrame({
    "Dataset": [
        "GSE151530 (HBV subset)", "GSE149614 (HBV+ subset)",
        "GSE140228 (HCC only)", "GSE156625 (Viral only)",
        "GSE129933 (Healthy only)", "GSE136103 (No mouse)"
    ],
    "Before": [
        len(meta151530), len(meta149614),
        len(meta140228), 73589,
        len(meta129933), "~80,000 (human + mouse)"
    ],
    "After": [
        len(hbv_cells), len(hbv_cells_149614),
        len(hcc_cells_140228), "~16,001 (Viral=1)",
        len(healthy_129933), "~78,000 (human only)"
    ],
    "Rule": [
        "Keep 5 HBV patients (H43, H54, H63, H68, H73)",
        "Keep virus == 'HBV'",
        "Keep Histology == 'HCC'",
        "Keep ViralvsNonViral == 1",
        "Keep group == 'Non-Diseased'",
        "Exclude mouse GSMs"
    ]
})
print(summary.to_string(index=False))

print("\n✅ Verification complete. Review the tables above.")
print("Run this script to confirm before applying any filters.")
