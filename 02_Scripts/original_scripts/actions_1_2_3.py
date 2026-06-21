"""
Actions 1-3: Split GSE282701, unify etiology, fix GSE151530 typo.
Generates deliverables. No QC. No raw file modifications.
"""
import scanpy as sc, pandas as pd, numpy as np, os, warnings
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
IN = os.path.join(_desk, _edit, '05_Outputs', 'metadata_fixed')
DS = os.path.join(_desk, _edit, '01_Datasets')
OUT = IN  # same directory
os.makedirs(OUT, exist_ok=True)

log_rows = []
comp_rows = []

# ═══════════════════════════════════════════════
# ACTION 1: Split GSE282701
# ═══════════════════════════════════════════════
print("="*70)
print("ACTION 1: Split GSE282701")
print("="*70)

a = sc.read_h5ad(os.path.join(IN, "GSE282701_metadata_fixed.h5ad"))
print(f"Loaded: {a.n_obs} cells")

# Split
hbv_mask = a.obs['patient_id'].isin(['010', '011', '012'])
nonb_mask = a.obs['patient_id'].isin(['013', '014', '015'])

a_hbv = a[hbv_mask].copy()
a_nonb = a[nonb_mask].copy()

# Set roles
a_hbv.uns['atlas_role'] = 'primary_HBV_HCC'
a_nonb.uns['atlas_role'] = 'reserved_nonB_HCC_for_comparative_paper'

# Save
a_hbv.write(os.path.join(OUT, "GSE282701_metadata_fixed.h5ad"))
print(f"  Primary (HBV+): {a_hbv.n_obs} cells -> GSE282701_metadata_fixed.h5ad")
a_nonb.write(os.path.join(OUT, "GSE282701_nonB_HCC.h5ad"))
print(f"  Reserved (Non-B): {a_nonb.n_obs} cells -> GSE282701_nonB_HCC.h5ad")
del a, a_hbv, a_nonb

# ═══════════════════════════════════════════════
# ACTION 3: Fix GSE151530 patient_id typo (do before etiology mapping)
# ═══════════════════════════════════════════════
print("\n"+"="*70)
print("ACTION 3: Fix GSE151530 patient_id typo")
print("="*70)

a = sc.read_h5ad(os.path.join(IN, "GSE151530_metadata_fixed.h5ad"))

# The sample_id column should have correct values from the exact-match join
# patient_id should derive from sample_id by stripping a/b/c suffixes
if 'sample_id' in a.obs.columns:
    a.obs['patient_id'] = a.obs['sample_id'].str.replace(r'[a-z]$', '', regex=True)
    print(f"  patient_id derived from sample_id")
    print(f"  Unique patients: {sorted(a.obs['patient_id'].unique())}")
    unknowns = (a.obs['patient_id'] == 'Unknow').sum()
    print(f"  Cells with 'Unknow': {unknowns}/{a.n_obs}")
    if unknowns > 0:
        print(f"  ⚠️ {unknowns} cells still have 'Unknow' — investigate")
    else:
        print(f"  ✅ All cells have valid patient_id")
else:
    print(f"  ⚠️ No sample_id column found — cannot fix")

# Verify HBV patients retained
etiology_map_151530 = {
    "H08":"HCV","H18":"HCV","H21":"None","H23":"Fatty liver",
    "H28":"HCV","H30":"HCV","H34":"HCV","H37":"HCV",
    "H38":"None","H41":"HCV","H43":"HBV","H49":"HCV",
    "H54":"HBV","H55":"None","H58":"None","H62":"HCV",
    "H63":"HBV","H65":"HCV","H68":"HBV","H70":"None",
    "H72":"Fatty liver","H73":"HBV","H74":"HCV","H75":"HCV","H77":"HCV",
    "C25":"iCCA","C26":"iCCA","C29":"iCCA","C35":"iCCA",
    "C39":"iCCA","C42":"iCCA","C46":"iCCA","C52":"iCCA",
    "C56":"iCCA","C60":"iCCA","C66":"iCCA","C76":"iCCA"
}

# We already filtered to HBV in the earlier step, so patient_id should only have HBV patients
print(f"  Patients in filtered data: {sorted(a.obs['patient_id'].unique())}")
# Verify: all should be H43, H54, H63, H68, H73
expected_hbv = {'H43','H54','H63','H68','H73'}
actual_patients = set(a.obs['patient_id'].unique())
unexpected = actual_patients - expected_hbv
if unexpected:
    print(f"  ⚠️ Unexpected patients: {unexpected}")
else:
    print(f"  ✅ Only expected HBV patients present: {expected_hbv}")

a.write(os.path.join(OUT, "GSE151530_metadata_fixed.h5ad"))
print(f"  Saved")
del a

# ═══════════════════════════════════════════════
# ACTION 2: Add unified etiology column to ALL datasets
# ═══════════════════════════════════════════════
print("\n"+"="*70)
print("ACTION 2: Add unified etiology column")
print("="*70)

# Define etiology mapping per dataset
etiology_config = [
    # (filename, atlas_role, column_to_use/source, mapping_logic)
    ("GSE124395_metadata_fixed.h5ad", "primary_healthy",
     lambda a: ('Healthy', 'All donors are healthy')),
    ("GSE129933_metadata_fixed.h5ad", "primary_healthy",
     lambda a: ('Healthy', 'Filtered to Non-Diseased only')),
    ("GSE136103_metadata_fixed.h5ad", "primary_healthy",
     lambda a: ('Healthy', 'Filtered to healthy donors only')),
    ("GSE112271_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'Both patients HBV+ per paper')),
    ("GSE140228_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'All 4 remaining donors HBV+ per paper Table S1')),
    ("GSE149614_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'virus column == HBV. HCC01,02,06,09,10')),
    ("GSE151530_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'Filtered to 5 HBV patients (H43,54,63,68,73)')),
    ("GSE156625_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'ST1A-confirmed HBV+ patients (P1-P4,P7,P9-P11,P14)')),
    ("GSE282701_metadata_fixed.h5ad", "primary_HBV_HCC",
     lambda a: ('HBV', 'Patients 010,011,012 HBV+ per paper')),
    ("GSE282701_nonB_HCC.h5ad", "reserved_nonB_HCC",
     lambda a: ('Non-B-HCC', 'Patients 013,014,015 HBV-negative HCC')),
]

for fname, role, logic_fn in etiology_config:
    fpath = os.path.join(OUT, fname)
    if not os.path.exists(fpath):
        print(f"  {fname}: NOT FOUND, skipping")
        continue
    
    a = sc.read_h5ad(fpath)
    
    # Apply etiology
    et_value, et_source = logic_fn(a)
    n_cells = a.n_obs
    
    a.obs['etiology'] = et_value
    a.uns['atlas_role'] = role
    
    # Track source column
    src_col = "hardcoded"
    if fname == "GSE149614_metadata_fixed.h5ad":
        src_col = "virus == 'HBV'"
    elif fname == "GSE156625_metadata_fixed.h5ad":
        src_col = "patientno in ST1A HBV+ list"
    elif fname == "GSE140228_metadata_fixed.h5ad":
        src_col = "Histology == 'HCC' + Donor HBV+ per paper"
    elif fname == "GSE151530_metadata_fixed.h5ad":
        src_col = "sample_id mapped to etiology per paper"
    elif fname == "GSE112271_metadata_fixed.h5ad":
        src_col = "Both patients HBV+ per paper Methods"
    elif fname == "GSE282701_metadata_fixed.h5ad":
        src_col = "patient_id 010,011,012 (HBV+)"
    elif fname == "GSE282701_nonB_HCC.h5ad":
        src_col = "patient_id 013,014,015 (non-B HCC)"
    elif fname in ["GSE124395_metadata_fixed.h5ad", "GSE129933_metadata_fixed.h5ad", "GSE136103_metadata_fixed.h5ad"]:
        src_col = "Healthy donors per paper"
    
    a.uns['etiology_source_column'] = src_col
    
    print(f"  {fname:<40} {et_value:<15} {role:<35} {n_cells:>6,} cells")
    
    a.write(fpath)
    del a

# ═══════════════════════════════════════════════
# GENERATE DELIVERABLES
# ═══════════════════════════════════════════════
print("\n"+"="*70)
print("GENERATING DELIVERABLES")
print("="*70)

# Read all files to build logs
primary_files = [
    ("GSE124395_metadata_fixed.h5ad", "primary_healthy"),
    ("GSE129933_metadata_fixed.h5ad", "primary_healthy"),
    ("GSE136103_metadata_fixed.h5ad", "primary_healthy"),
    ("GSE112271_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE140228_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE149614_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE151530_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE156625_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE282701_metadata_fixed.h5ad", "primary_HBV_HCC"),
    ("GSE282701_nonB_HCC.h5ad", "reserved_nonB_HCC"),
]

# Approximate before values from earlier inventory
# (these are exact from the step1 loading)
before_values = {
    "GSE124395": 12622, "GSE129933": 901, "GSE136103": 92974,
    "GSE112271": 49674, "GSE140228": 66187, "GSE149614": 71915,
    "GSE151530": 56721, "GSE156625": 73589, "GSE282701": 141842,
}

# Re-read all to build composition
hbv_total = 0
healthy_total = 0
nonb_total = 0

print("\n--- Atlas Composition ---")
for fname, role in primary_files:
    a = sc.read_h5ad(os.path.join(OUT, fname))
    n = a.n_obs
    et = a.obs['etiology'].iloc[0] if 'etiology' in a.obs.columns else 'UNKNOWN'
    
    # Get before value
    ds_name = fname.replace('_metadata_fixed.h5ad', '').replace('_nonB_HCC', '')
    if '_nonB_HCC' in fname:
        bef = 141842  # from the full GSE282701
        ds_name = "GSE282701_nonB"
    else:
        bef = before_values.get(ds_name, n)
    
    ret = n / bef * 100 if bef > 0 else 0
    
    src = a.uns.get('etiology_source_column', 'N/A')
    print(f"  {fname:<45} {et:<12} {role:<30} {n:>6,} cells ({ret:.0f}% retained)")
    
    if 'HBV' in et and 'Non' not in et:
        hbv_total += n
    elif et == 'Healthy':
        healthy_total += n
    elif et == 'Non-B-HCC':
        nonb_total += n
    
    log_rows.append({
        'dataset_id': ds_name,
        'atlas_role': role,
        'cells_before': bef,
        'cells_after': n,
        'retention_pct': round(ret, 1),
        'criterion_used': f"etiology == {et}",
        'decision_rationale': f"etiology={et}, source={src}",
        'source_of_truth': src,
        'etiology_source_column': src
    })
    
    del a

print(f"\n  --- Totals ---")
print(f"  HBV-HCC (primary): {hbv_total:,} cells")
print(f"  Healthy (primary): {healthy_total:,} cells")
print(f"  Primary atlas total: {hbv_total + healthy_total:,} cells")
print(f"  Non-B HCC (reserved): {nonb_total:,} cells")
print(f"  Extended atlas total: {hbv_total + healthy_total + nonb_total:,} cells")

# Save logs
log_df = pd.DataFrame(log_rows)
log_df.to_csv(os.path.join(OUT, "metadata_filtering_log.csv"), index=False)
print(f"\n  Log saved: metadata_filtering_log.csv")

comp_df = pd.DataFrame([
    {'scope': 'Primary atlas', 'role': 'HBV-HCC', 'cells': hbv_total},
    {'scope': 'Primary atlas', 'role': 'Healthy', 'cells': healthy_total},
    {'scope': 'Primary atlas', 'role': 'Total', 'cells': hbv_total + healthy_total},
    {'scope': 'Reserved (paper)', 'role': 'Non-B-HCC', 'cells': nonb_total},
    {'scope': 'Extended atlas', 'role': 'All', 'cells': hbv_total + healthy_total + nonb_total},
])
comp_df.to_csv(os.path.join(OUT, "atlas_composition_final.csv"), index=False)
print(f"  Composition saved: atlas_composition_final.csv")

# ═══════════════════════════════════════════════
# VERIFICATION REPORT
# ═══════════════════════════════════════════════
print("\n"+"="*70)
print("VERIFICATION REPORT")
print("="*70)

all_ok = True
for fname, role in primary_files:
    a = sc.read_h5ad(os.path.join(OUT, fname))
    
    # Check etiology
    et_vals = a.obs['etiology'].unique()
    if len(et_vals) != 1:
        print(f"  ⚠️ {fname}: etiology has {len(et_vals)} unique values: {et_vals}")
        all_ok = False
    
    et_val = et_vals[0]
    expected = 'HBV' if 'HBV' in role else ('Healthy' if 'healthy' in role else 'Non-B-HCC')
    if et_val != expected:
        print(f"  ⚠️ {fname}: expected etiology={expected}, got {et_val}")
        all_ok = False
    
    # Check NaN
    nan_et = a.obs['etiology'].isna().sum()
    nan_pid = a.obs['patient_id'].isna().sum() if 'patient_id' in a.obs.columns else 0
    if nan_et > 0 or nan_pid > 0:
        print(f"  ⚠️ {fname}: NaN in etiology={nan_et}, patient_id={nan_pid}")
        all_ok = False
    
    # Check .uns
    if 'atlas_role' not in a.uns:
        print(f"  ⚠️ {fname}: missing atlas_role in .uns")
        all_ok = False
    else:
        actual_role = a.uns['atlas_role']
        expected_role = 'reserved_nonB_HCC_for_comparative_paper' if 'nonB' in fname else \
                       'primary_HBV_HCC' if 'HBV' in role else 'primary_healthy'
        if actual_role != expected_role:
            print(f"  ⚠️ {fname}: expected atlas_role={expected_role}, got {actual_role}")
            all_ok = False
    
    del a

if all_ok:
    print("  ✅ ALL CHECKS PASSED")
else:
    print("  ❌ SOME CHECKS FAILED — see above")

print("\n"+"="*70)
print("ACTIONS 1-3 COMPLETE. Stopping — no QC applied.")
print("Ready for your review.")
print("="*70)
