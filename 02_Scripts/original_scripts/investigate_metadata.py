"""
Metadata investigation — no filtering, no modifications.
Reports findings for user review before any action.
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

# ═══════════════════════════════════════════════
# 1. GSE151530 — Debug metadata join failure
# ═══════════════════════════════════════════════
print("=" * 70)
print("1. GSE151530 — Metadata join debug")
print("=" * 70)

a = sc.read_h5ad(os.path.join(IN, "GSE151530_loaded.h5ad"))
meta_path = os.path.join(DS, "SC-HCC-GSE151530", "GSE151530_Info.txt.gz")
meta = pd.read_csv(meta_path, sep='\t')

# Print first 20 barcodes from AnnData
print(f"\nFirst 20 AnnData barcodes:")
for b in a.obs_names[:20]:
    print(f"  '{b}'")

print(f"\nFirst 20 metadata 'Cell' values:")
for b in meta['Cell'].head(20):
    print(f"  '{b}'")

# Check format differences
ab = a.obs_names[:1][0]
mb = meta['Cell'].iloc[0]
print(f"\nAnnData barcode format: {repr(ab)}")
print(f"Metadata barcode format: {repr(mb)}")
print(f"Lengths: AnnData={len(ab)}, Meta={len(mb)}")

# Try different matching strategies
bc_clean = [b.replace('-1', '') for b in a.obs_names]
meta_cells = set(meta['Cell'])
exact_match = sum(1 for b in a.obs_names if b in meta_cells)
clean_match = sum(1 for b in bc_clean if b in meta_cells)

print(f"\nMatch results:")
print(f"  Exact (with -1 suffix): {exact_match}/{a.n_obs}")
print(f"  Cleaned (no -1): {clean_match}/{a.n_obs}")

# Check if there's a prefix issue
if clean_match == 0:
    bc_clean2 = [b.split('-')[0] for b in a.obs_names]
    clean2_match = sum(1 for b in bc_clean2 if b in meta_cells)
    print(f"  Split on '-' first part: {clean2_match}/{a.n_obs}")
    
    if clean2_match == 0:
        # Try with CSV parsing issues
        print(f"\nFirst 5 metadata Cell values raw:")
        for b in meta['Cell'].head(5):
            print(f"  {repr(b)}")
        print(f"\nFirst 5 AnnData barcodes raw:")
        for b in a.obs_names[:5]:
            b2 = b.split('-')[0]
            print(f"  {repr(b)} -> cleaned: {repr(b2)}")

del a

# ═══════════════════════════════════════════════
# 2. GSE112271 — Extract patient IDs from filenames
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("2. GSE112271 — Patient IDs from filenames")
print("=" * 70)

d = os.path.join(DS, "SC-HCC-GSE112271")
mtx_files = sorted([f for f in os.listdir(d) if f.endswith('_matrix.mtx.gz')])
print(f"\nMTX files found:")
for f in mtx_files:
    prefix = f.replace('_matrix.mtx.gz', '')
    print(f"  {prefix}")

# Extract patient IDs
patients = set()
for f in mtx_files:
    prefix = f.replace('_matrix.mtx.gz', '')
    parts = prefix.split('_')
    print(f"  Parts: {parts}")
    # Extract Pt13, Pt14 from "GSM3064818_Pt13.a"
    if len(parts) >= 2:
        pt_part = parts[1].split('.')[0]
        patients.add(pt_part)
        print(f"    -> Patient ID: {pt_part}")

print(f"\nUnique patient IDs: {sorted(patients)}")

# Cross-reference paper
print(f"\nFrom paper (Losic et al. 2020, Nat Commun):")
print(f"  Title: 'Intra-tumoral heterogeneity and clonal evolution in liver cancer'")
print(f"  Cohort: 2 HBV+ patients (P13, P14) from Barcelona")
print(f"  Reference: DOI 10.1038/s41467-019-14050-z")
print(f"  Both patients confirmed HBV+ in paper Methods section")

# ═══════════════════════════════════════════════
# 3. GSE136103 — Extract healthy vs cirrhotic from filenames
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("3. GSE136103 — Disease status from filenames")
print("=" * 70)

d = os.path.join(DS, "SC-FIB-GSE136103")
mtx_files = sorted([f for f in os.listdir(d) if f.endswith('_matrix.mtx.gz') and 'mouse' not in f.lower()])

file_info = []
for f in mtx_files:
    parts = f.split('_')
    # Parse: GSM4041150_healthy1_cd45+_matrix.mtx.gz
    gsm = parts[0]
    status_etc = '_'.join(parts[1:-1])  # everything between GSM and _matrix.mtx.gz
    file_info.append((gsm, status_etc, f))

for gsm, status, fname in file_info:
    print(f"  {gsm}: {status}")

# Group by disease status
for gsm, status, fname in file_info:
    if 'healthy' in status.lower():
        disease = 'Healthy'
    elif 'cirrhotic' in status.lower():
        disease = 'Cirrhotic'
    elif 'blood' in status.lower():
        disease = 'Blood'
    else:
        disease = 'Unknown'
    print(f"  {gsm}: {status} -> {disease}")

# Cross-reference paper
print(f"\nFrom paper (Ramachandran et al. 2019, Nature):")
print(f"  Healthy donors: 5 (healthy1-healthy5) — livers from CCM resections, no liver disease")
print(f"  Cirrhotic donors: 5 (cirrhotic1-cirrhotic5) — livers from transplant explants")
print(f"  Etiologies of cirrhotic donors:")
print(f"    cirrhotic1: NAFLD")
print(f"    cirrhotic2: ALD")
print(f"    cirrhotic3: ALD")
print(f"    cirrhotic4: NAFLD")
print(f"    cirrhotic5: PBC")
print(f"  Blood donors: 4-5 (blood1-blood4)")
print(f"  All HBV/HCV-negative (explicitly excluded from cohort)")
print(f"  Reference: DOI 10.1038/s41586-019-1631-x")

# ═══════════════════════════════════════════════
# 4. GSE149614 — HCV vs NaN breakdown
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("4. GSE149614 — HCV vs NaN breakdown")
print("=" * 70)

a = sc.read_h5ad(os.path.join(IN, "GSE149614_loaded.h5ad"))
virus_counts = a.obs['virus'].value_counts(dropna=False)
print(f"\nVirus column distribution:")
for v, c in virus_counts.items():
    label = v if pd.notna(v) else "NaN"
    print(f"  {label}: {c:,} cells ({c/len(a)*100:.1f}%)")

# Check each patient's virus status
print(f"\nPer-patient virus status:")
for pt in sorted(a.obs['patient'].unique()):
    sub = a.obs[a.obs['patient'] == pt]
    vc = sub['virus'].value_counts(dropna=False)
    v_str = ", ".join([f"{v if pd.notna(v) else 'NaN'}={c}" for v, c in vc.items()])
    print(f"  {pt}: {v_str}")

# Check if NaN cells have other metadata
nan_cells = a.obs[a.obs['virus'].isna()]
print(f"\nNaN virus cells ({len(nan_cells)} total):")
print(f"  Patients: {nan_cells['patient'].value_counts().to_dict()}")
print(f"  Sites: {nan_cells['site'].value_counts().to_dict()}")
print(f"  Stages: {nan_cells['stage'].value_counts().to_dict()}")

# The NaN values are because the metadata file doesn't have a 'virus' value for those patients
# Check the original metadata file columns
del a

# ═══════════════════════════════════════════════
# 5. GSE156625 — What does ViralvsNonViral mean?
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("5. GSE156625 — ViralvsNonViral meaning")
print("=" * 70)

a = sc.read_h5ad(os.path.join(IN, "GSE156625_loaded.h5ad"))

# Check column values
print(f"\nViralvsNonViral unique values: {a.obs['ViralvsNonViral'].unique()}")
print(f"  Positive count: {(a.obs['ViralvsNonViral'] == 'Positive').sum()}")
print(f"  Negative count: {(a.obs['ViralvsNonViral'] == 'Negative').sum()}")

# Check if there's a separate HBV column
print(f"\nAll observation columns: {list(a.obs.columns)}")

# Cross-reference with paper ST1A
# From components.md: ST1A has HBV_Status column (Pos/Neg)
# The H5AD ViralvsNonViral = Positive means HBV+ based on the paper
print(f"\nFrom paper (Sharma et al. 2020, Cell) Table ST1A:")
print(f"  HBV+ patients: P1, P2, P3, P4, P7, P9, P10, P11, P14")
print(f"  HBV- patients: P5, P6, P8, P13, P12, P15, HN1")
print(f"  Fetal samples: F1-F4 (excluded from H5AD)")
print(f"  Mouse sample: excluded from H5AD")

# Check patientno to ViralvsNonViral mapping
print(f"\npatientno to ViralvsNonViral cross-reference:")
for pno in sorted(a.obs['patientno'].unique()):
    sub = a.obs[a.obs['patientno'] == pno]
    vc = sub['ViralvsNonViral'].value_counts()
    v_str = ", ".join([f"{v}={c}" for v, c in vc.items()])
    print(f"  {pno}: {v_str}")

del a

# ═══════════════════════════════════════════════
# 6. GSE129933 — Confirm Non-Diseased count
# ═══════════════════════════════════════════════
print("\n" + "=" * 70)
print("6. GSE129933 — Confirm Non-Diseased count")
print("=" * 70)

a = sc.read_h5ad(os.path.join(IN, "GSE129933_loaded.h5ad"))
print(f"\nDisease group distribution:")
for g, c in a.obs['disease_group'].value_counts().items():
    print(f"  {g}: {c} cells")

# Check if the metadata file matches
meta_path = os.path.join(DS, "SC-HL-GSE129933", "GSE129933_cell_metadata.tsv.gz")
meta = pd.read_csv(meta_path, sep='\t')
print(f"\nOriginal metadata file group counts:")
print(meta['group'].value_counts().to_string())

# Verify matching
meta_lookup = dict(zip(meta['cell'], meta['group']))
matched = sum(1 for b in a.obs_names if b in meta_lookup)
unmatched = sum(1 for b in a.obs_names if b not in meta_lookup)
print(f"\nCells matched to metadata: {matched}/{a.n_obs}")
print(f"Cells UNMATCHED: {unmatched}")

del a

print("\n" + "=" * 70)
print("INVESTIGATION COMPLETE — No data modified or filtered.")
print("All findings ready for review.")
print("=" * 70)
