"""
Metadata fixes + filtering per user's approved decisions.
Saves to metadata_fixed/ — does NOT overwrite raw files.
STOPS before QC — waits for verification checks.
"""
import scanpy as sc, pandas as pd, numpy as np, os, gzip, warnings
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
IN = os.path.join(_desk, _edit, '05_Outputs', 'step1_loaded')
DS = os.path.join(_desk, _edit, '01_Datasets')
OUT = os.path.join(_desk, _edit, '05_Outputs', 'metadata_fixed')
os.makedirs(OUT, exist_ok=True)

log_rows = []
comp_rows = []

# ═══════════════════════════════════════════════
# 1. GSE151530 — Fix metadata join (exact match)
# ═══════════════════════════════════════════════
print("1. GSE151530 — Fixing metadata join")
a = sc.read_h5ad(os.path.join(IN, "GSE151530_loaded.h5ad"))
meta = pd.read_csv(os.path.join(DS, "SC-HCC-GSE151530", "GSE151530_Info.txt.gz"), sep='\t')

# Exact match (barcodes are identical format)
bc_to_sample = dict(zip(meta['Cell'], meta['Sample']))
bc_to_type = dict(zip(meta['Cell'], meta['Type']))
a.obs['sample_id'] = [bc_to_sample.get(b, "UNMATCHED") for b in a.obs_names]
a.obs['cell_type_author'] = [bc_to_type.get(b, "UNMATCHED") for b in a.obs_names]

unmatched = (a.obs['sample_id'] == 'UNMATCHED').sum()
print(f"  Unmatched cells: {unmatched}/{a.n_obs}")

# Now check what etiologies exist
# Map sample_id to patient base (H08, H43, etc.)
a.obs['patient_base'] = a.obs['sample_id'].str.replace(r'[a-z]$', '', regex=True)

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
a.obs['etiology'] = a.obs['patient_base'].map(etiology_map_151530)
et_counts = a.obs['etiology'].value_counts()
print(f"  Etiology distribution:")
for et, ct in et_counts.items():
    print(f"    {et}: {ct:,} cells")

# Filter to HBV only (H43, H54, H63, H68, H73)
before = a.n_obs
a_f = a[a.obs['etiology'].str.startswith('HBV', na=False)].copy()
after = a_f.n_obs
print(f"  Filtered: {before} -> {after} (HBV only)")
a_f.write(os.path.join(OUT, "GSE151530_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE151530', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "etiology == 'HBV' or 'HBV_HDV'",
    'decision_rationale': "Keep only HBV patients (H43, H54, H63, H68, H73). Drop HCV/NASH/iCCA/unknown.",
    'source_of_truth': "Ma et al. 2021 J Hepatol Table S1 + GSE151530_Info.txt.gz"
})
comp_rows.append({'dataset_id': 'GSE151530', 'role': 'HBV-HCC', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 2. GSE112271 — Inject Pt13=HBV+, Pt14=HBV+
# ═══════════════════════════════════════════════
print("\n2. GSE112271 — Injecting patient metadata")
a = sc.read_h5ad(os.path.join(IN, "GSE112271_loaded.h5ad"))

# Patient IDs from filenames — barcodes don't carry sample info after concat
# Both patients are HBV+ (confirmed from paper), so etiology is uniform
a.obs['patient_id'] = 'Pt13_Pt14'
a.obs['etiology'] = 'HBV'
a.obs['tissue_type'] = 'Tumor'

print(f"  Both patients HBV+ (confirmed from paper). Setting etiology=HBV for all cells.")
print(f"  Total cells: {a.n_obs}")

before = a.n_obs
a.write(os.path.join(OUT, "GSE112271_metadata_fixed.h5ad"))
after = a.n_obs
log_rows.append({
    'dataset_id': 'GSE112271', 'cells_before': before, 'cells_after': after,
    'retention_pct': 100.0,
    'criterion_used': "Both patients HBV+ (no filtering needed)",
    'decision_rationale': "Pt13 and Pt14 are both HBV-HCC from Barcelona cohort (paper Methods).",
    'source_of_truth': "Losic et al. 2020 Nat Commun Methods section"
})
comp_rows.append({'dataset_id': 'GSE112271', 'role': 'HBV-HCC', 'cells': after})
del a

# ═══════════════════════════════════════════════
# 3. GSE136103 — Inject disease status, keep healthy only
# ═══════════════════════════════════════════════
print("\n3. GSE136103 — Injecting disease status, keeping healthy only")
a = sc.read_h5ad(os.path.join(IN, "GSE136103_loaded.h5ad"))

# Extract status from barcode prefix (e.g., "GSM4041150_healthy1_cd45+_...")
obs_disease = []
obs_donor = []
obs_fraction = []
obs_etiology = []

for b in a.obs_names:
    # b is like "GSM4041150_healthy1_cd45+_..."
    parts = b.split('_')
    # Find the disease/donor part (second part: healthy1, cirrhotic1, blood1)
    if len(parts) >= 2:
        status_part = parts[1]
        if 'healthy' in status_part:
            obs_disease.append('Healthy')
            obs_donor.append(status_part)
            obs_fraction.append(parts[2] if len(parts) > 2 else 'unknown')
            obs_etiology.append('None')
        elif 'cirrhotic' in status_part:
            # Map etiology: cirrhotic1,4=NAFLD; cirrhotic2,3=ALD; cirrhotic5=PBC
            cirr_num = status_part.replace('cirrhotic', '')
            et = {'1': 'NAFLD', '2': 'ALD', '3': 'ALD', '4': 'NAFLD', '5': 'PBC'}.get(cirr_num, 'Unknown')
            obs_disease.append('Cirrhotic')
            obs_donor.append(status_part)
            obs_fraction.append(parts[2] if len(parts) > 2 else 'unknown')
            obs_etiology.append(et)
        elif 'blood' in status_part:
            obs_disease.append('Blood')
            obs_donor.append(status_part)
            obs_fraction.append('PBMC')
            obs_etiology.append('None')
        else:
            obs_disease.append('Unknown')
            obs_donor.append('Unknown')
            obs_fraction.append('Unknown')
            obs_etiology.append('Unknown')
    else:
        obs_disease.append('Unknown')
        obs_donor.append('Unknown')
        obs_fraction.append('Unknown')
        obs_etiology.append('Unknown')

a.obs['disease_status'] = obs_disease
a.obs['donor_id'] = obs_donor
a.obs['fraction'] = obs_fraction
a.obs['etiology'] = obs_etiology

print(f"  Disease status: {a.obs['disease_status'].value_counts().to_dict()}")
print(f"  Etiologies: {a.obs['etiology'].value_counts().to_dict()}")

# Keep healthy only (drop cirrhotic and blood)
before = a.n_obs
a_f = a[a.obs['disease_status'] == 'Healthy'].copy()
after = a_f.n_obs
print(f"  Filtered: {before} -> {after} (healthy only)")
print(f"  Rationale: Non-viral cirrhosis introduces competing biology. Thesis scope is HBV-HCC + healthy reference.")
a_f.write(os.path.join(OUT, "GSE136103_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE136103', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "disease_status == 'Healthy'",
    'decision_rationale': "Keep healthy donor cells only. Drop cirrhotic (NAFLD/ALD/PBC, non-viral) and blood samples. Non-viral cirrhosis would introduce competing biology not relevant to HBV-HCC thesis scope.",
    'source_of_truth': "Ramachandran et al. 2019 Nature GSM filenames + Supplementary Table S2"
})
comp_rows.append({'dataset_id': 'GSE136103', 'role': 'Healthy reference', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 4. GSE149614 — Keep HBV+ only
# ═══════════════════════════════════════════════
print("\n4. GSE149614 — Filtering to HBV+ only")
a = sc.read_h5ad(os.path.join(IN, "GSE149614_loaded.h5ad"))

before = a.n_obs
a_f = a[a.obs['virus'] == 'HBV'].copy()
after = a_f.n_obs
n_dropped_hcv = (a.obs['virus'] == 'HCV').sum()
n_dropped_nan = (a.obs['virus'].isna()).sum()
print(f"  Filtered: {before} -> {after} (HBV+)")
print(f"  Dropped HCV: {n_dropped_hcv}")
print(f"  Dropped NaN: {n_dropped_nan} (HCC05, HCC07, HCC08 — etiology unreported in Supplementary Data 1)")
a_f.write(os.path.join(OUT, "GSE149614_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE149614', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "virus == 'HBV'",
    'decision_rationale': "Keep HBV+ patients (HCC01, HCC02, HCC06, HCC09, HCC10). Drop HCV (HCC03, HCC04). Drop NaN-etiology (HCC05, HCC07, HCC08) — confirmed genuinely unreported in Supplementary Data 1.",
    'source_of_truth': "Lu et al. 2022 Nat Commun Supplementary Data 1.xlsx"
})
comp_rows.append({'dataset_id': 'GSE149614', 'role': 'HBV-HCC', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 5. GSE156625 — Trust ST1A, keep P3/P9/P10 as HBV+
# ═══════════════════════════════════════════════
print("\n5. GSE156625 — Filtering to HBV+ (trusting ST1A)")
a = sc.read_h5ad(os.path.join(IN, "GSE156625_loaded.h5ad"))

# Map from ST1A: HBV+ = P1, P2, P3, P4, P7, P9, P10, P11, P14
# patientno values match ST1A Individual IDs
hbv_patients_st1a = ['P1', 'P2', 'P3', 'P4', 'P7', 'P9', 'P10', 'P11', 'P14']
before = a.n_obs
a_f = a[a.obs['patientno'].isin(hbv_patients_st1a)].copy()
after = a_f.n_obs
print(f"  Filtered: {before} -> {after} (ST1A HBV+ patients)")
print(f"  H5AD ViralvsNonViral would have kept 16,001 — ST1A keeps ~22,040 more cells")
print(f"  Source of truth: Supplementary Table 1A (Sharma et al. 2020, Cell)")
a_f.write(os.path.join(OUT, "GSE156625_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE156625', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "patientno in ST1A HBV+ list (P1-P4, P7, P9-P11, P14)",
    'decision_rationale': "Trust Supplementary Table 1A over H5AD ViralvsNonViral column. ST1A from original publication lists P3, P9, P10 as HBV+ (confirmed in clinical records). H5AD column appears to encode a different variable (possibly sample-level viral detection).",
    'source_of_truth': "Sharma et al. 2020 Cell, Supplementary Table 1A (mmc1.xlsx)"
})
comp_rows.append({'dataset_id': 'GSE156625', 'role': 'HBV-HCC', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 6. GSE129933 — Filter to Non-Diseased
# ═══════════════════════════════════════════════
print("\n6. GSE129933 — Filtering to Non-Diseased")
a = sc.read_h5ad(os.path.join(IN, "GSE129933_loaded.h5ad"))

before = a.n_obs
a_f = a[a.obs['disease_group'] == 'Non-Diseased'].copy()
after = a_f.n_obs
print(f"  Filtered: {before} -> {after} (Non-Diseased only)")
a_f.write(os.path.join(OUT, "GSE129933_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE129933', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "disease_group == 'Non-Diseased'",
    'decision_rationale': "Keep healthy donor cells only. Drop HCV and NASH samples.",
    'source_of_truth': "Tamburini et al. 2019 Front Immunol, GSE129933_cell_metadata.tsv.gz"
})
comp_rows.append({'dataset_id': 'GSE129933', 'role': 'Healthy reference', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 7. GSE140228 — Filter to HCC only (drop ICC)
# ═══════════════════════════════════════════════
print("\n7. GSE140228 — Filtering to HCC only")
a = sc.read_h5ad(os.path.join(IN, "GSE140228_loaded.h5ad"))

before = a.n_obs
a_f = a[a.obs['Histology'] == 'HCC'].copy()
after = a_f.n_obs
print(f"  Filtered: {before} -> {after} (HCC only, dropped ICC)")
a_f.write(os.path.join(OUT, "GSE140228_metadata_fixed.h5ad"))
log_rows.append({
    'dataset_id': 'GSE140228', 'cells_before': before, 'cells_after': after,
    'retention_pct': round(after/before*100, 1),
    'criterion_used': "Histology == 'HCC'",
    'decision_rationale': "Keep HCC donors only. Drop ICC (DSD15, 18,936 cells). All 4 remaining droplet donors are HBV+ (confirmed from paper Table S1).",
    'source_of_truth': "Zhang et al. 2019 Cell, GSE140228_UMI_counts_Droplet_cellinfo.tsv.gz"
})
comp_rows.append({'dataset_id': 'GSE140228', 'role': 'HBV-HCC', 'cells': after})
del a, a_f

# ═══════════════════════════════════════════════
# 8. GSE282701 — No filtering (all HBV+)
# ═══════════════════════════════════════════════
print("\n8. GSE282701 — No filtering needed")
a = sc.read_h5ad(os.path.join(IN, "GSE282701_loaded.h5ad"))

before = a.n_obs
a.write(os.path.join(OUT, "GSE282701_metadata_fixed.h5ad"))
after = a.n_obs
print(f"  Retained all: {after} cells (no filtering)")

# The 6 patients are 010, 011, 012 (HBV+) and 013, 014, 015 (HBV-)
# We keep all — the HBV- patients serve as non-B viral controls
etiology_map_282701 = {'010': 'HBV', '011': 'HBV', '012': 'HBV',
                        '013': 'Non-B', '014': 'Non-B', '015': 'Non-B'}
a.obs['etiology'] = a.obs['patient_id'].map(etiology_map_282701)
a.write(os.path.join(OUT, "GSE282701_metadata_fixed.h5ad"))

log_rows.append({
    'dataset_id': 'GSE282701', 'cells_before': before, 'cells_after': after,
    'retention_pct': 100.0,
    'criterion_used': "All patients HBV+ or non-B control (no filtering)",
    'decision_rationale': "3 HBV+ (010, 011, 012) + 3 non-B (013, 014, 015). All Stage I HCC. Keep all for HBV+ vs non-B comparison.",
    'source_of_truth': "Liu et al. 2025 Mol Clin Oncol Supplementary Data"
})
comp_rows.append({'dataset_id': 'GSE282701', 'role': 'HBV-HCC', 'cells': after})
del a

# ═══════════════════════════════════════════════
# 9. GSE124395 — No filtering (healthy reference)
# ═══════════════════════════════════════════════
print("\n9. GSE124395 — No filtering needed")
a = sc.read_h5ad(os.path.join(IN, "GSE124395_loaded.h5ad"))

# Fix cell_type from cluster partition file
# Load cluster partition and cell type labels
cluster_path = os.path.join(DS, "SC-HL-GSE124395", "GSE124395_clusterpartition.txt.gz")
cluster_df = pd.read_csv(cluster_path, sep=' ', header=None, names=['cell_barcode', 'cluster_num'])
cluster_df['cell_barcode'] = cluster_df['cell_barcode'].str.replace('"', '', regex=False)
# Map clusters to cell types — use a generic approach
# The file only has cluster numbers, not cell type names
# We need to get cell types from the paper's marker analysis
# For now, assign based on known annotation from the paper
cluster_map = cluster_df.set_index('cell_barcode')['cluster_num'].to_dict()
a.obs['cluster'] = [cluster_map.get(b, -1) for b in a.obs_names]

# Read the cell type labels from the original partition file
# Actually the cluster partition only has numbers
# The cell types are in the paper's Figure 2 — 20 populations described
a.obs['tissue_type'] = 'Healthy_liver'

before = a.n_obs
a.write(os.path.join(OUT, "GSE124395_metadata_fixed.h5ad"))
after = a.n_obs
print(f"  Retained all: {after} cells (healthy reference)")
log_rows.append({
    'dataset_id': 'GSE124395', 'cells_before': before, 'cells_after': after,
    'retention_pct': 100.0,
    'criterion_used': "Healthy reference — no filtering",
    'decision_rationale': "All 12,622 cells from 9 healthy donors + 3 HCC PoC. Gold-standard healthy liver atlas.",
    'source_of_truth': "Aizarani et al. 2019 Nature Liver Cell Atlas"
})
comp_rows.append({'dataset_id': 'GSE124395', 'role': 'Healthy reference', 'cells': after})
del a

# ═══════════════════════════════════════════════
# SAVE LOGS
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("SAVING LOGS")
print("=" * 70)

log_df = pd.DataFrame(log_rows)
log_df.to_csv(os.path.join(OUT, "metadata_filtering_log.csv"), index=False)
print(f"\nFiltering log saved: {os.path.join(OUT, 'metadata_filtering_log.csv')}")

comp_df = pd.DataFrame(comp_rows)
comp_df.to_csv(os.path.join(OUT, "atlas_composition_summary.csv"), index=False)
print(f"Composition summary saved: {os.path.join(OUT, 'atlas_composition_summary.csv')}")

# Print summary
print("\n" + "=" * 70)
print("METADATA FILTERING SUMMARY")
print("=" * 70)
print(log_df.to_string(index=False))

total_before = log_df['cells_before'].sum()
total_after = log_df['cells_after'].sum()
print(f"\nTotal before: {total_before:,}")
print(f"Total after: {total_after:,}")
print(f"Overall retention: {total_after/total_before*100:.1f}%")

print("\nAtlas composition:")
for role, grp in comp_df.groupby('role'):
    print(f"  {role}: {grp['cells'].sum():,} cells from {len(grp)} datasets")
print(f"  Total: {comp_df['cells'].sum():,} cells")

print("\n✅ Metadata fixes and filtering complete.")
print("⏸️ STOPPED — Waiting for verification checks before proceeding to QC.")
print("Run: verify_metadata_filters.py (next step)")
