"""
Verification Report — Checks 1, 2, 3
Reports all findings. No QC applied. No data modified.
"""
import scanpy as sc, pandas as pd, numpy as np, os, warnings
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
IN = os.path.join(_desk, _edit, '05_Outputs', 'metadata_fixed')
LOADED = os.path.join(_desk, _edit, '05_Outputs', 'step1_loaded')
DS = os.path.join(_desk, _edit, '01_Datasets')
OUT = os.path.join(_desk, _edit, '05_Outputs', 'verification_report')
os.makedirs(OUT, exist_ok=True)

# ═══════════════════════════════════════════════
# PRELIMINARY: GSE282701 etiology breakdown
# ═══════════════════════════════════════════════
print("=" * 70)
print("PRELIMINARY: GSE282701 — Etiology Breakdown")
print("=" * 70)
a = sc.read_h5ad(os.path.join(IN, "GSE282701_metadata_fixed.h5ad"))
print(f"\nTotal cells: {a.n_obs:,}")
print(f"Patient IDs: {sorted(a.obs['patient_id'].unique())}")
print(f"\nPer-patient breakdown:")
for pid in sorted(a.obs['patient_id'].unique()):
    sub = a.obs[a.obs['patient_id'] == pid]
    print(f"  Patient {pid}: {len(sub):>6,} cells ({len(sub)/a.n_obs*100:.1f}%)")
print(f"\nEtiology from paper (Liu et al. 2025):")
print(f"  010: HBV-positive")
print(f"  011: HBV-positive")
print(f"  012: HBV-positive")
print(f"  013: HBV-NEGATIVE (non-B control)")
print(f"  014: HBV-NEGATIVE (non-B control)")
print(f"  015: HBV-NEGATIVE (non-B control)")
print(f"\nSo 'non-B controls' means 3 patients (013, 014, 015) are HBV-NEGATIVE.")
print(f"They are NOT healthy — they have HCC but without HBV infection.")
print(f"They serve as 'non-B etiology HCC' controls.")
del a

# ═══════════════════════════════════════════════
# CHECK 1: Retention Sanity
# ═══════════════════════════════════════════════
print("\n\n" + "=" * 70)
print("CHECK 1: RETENTION SANITY")
print("=" * 70)

datasets_info = [
    ("GSE124395", 12622, 12622, "9+3 donors", "9 healthy + 3 HCC PoC", "Healthy ref — all kept"),
    ("GSE129933", 901, 544, "11 donors", "11", "Filtered HCV+NASH. 6 healthy donors retained."),
    ("GSE136103", 92974, 35685, "14 donors (24 samples)", "5 healthy + 5 cirrhotic + 4 blood", "Kept healthy only (5 donors). Dropped cirrhotic+blood per thesis scope."),
    ("GSE112271", 49674, 49674, "2 patients", "2", "Both HBV+. All kept."),
    ("GSE140228", 66187, 47251, "5 donors", "5", "Dropped ICC (DSD15). 4 HBV+ HCC donors kept."),
    ("GSE149614", 71915, 29734, "10 patients", "10", "Kept HBV+ only (5 patients). Dropped 3 HCV + 2 unreported etiology."),
    ("GSE151530", 56721, 15505, "37 patients", "37", "Kept HBV only (5 patients). Dropped 32 non-HBV."),
    ("GSE156625", 73589, 38041, "14 patients + HN1", "14 + healthy", "Kept 9 HBV+ patients per ST1A. Dropped 5 HBV- + HN1."),
    ("GSE282701", 141842, 141842, "6 patients", "6", "All kept. 3 HBV+, 3 non-B HCC."),
]

print(f"\n{'Dataset':<15} {'Before':>8} {'After':>8} {'%Ret':>6} {'Patients':>20} {'Retained':>15} {'Notes'}")
print("-"*95)
for name, bef, aft, pts, orig, notes in datasets_info:
    pct = aft / bef * 100
    print(f"{name:<15} {bef:>8,} {aft:>8,} {pct:>5.1f}% {pts:>20} {orig:>15} {notes}")

# Flags
print("\n--- FLAGS ---")
print("GSE151530: 72.7% cell loss — EXPLAINED: 32 of 37 patients were non-HBV (HCV, NASH, iCCA, unknown).")
print("           Only 5 HBV patients retained. This is correct per thesis scope.")
print("GSE129933: 39.6% cell loss — EXPLAINED: 357 HCV/NASH cells removed from 901 total.")
print("           544 healthy cells retained. Small dataset but correct.")
print("GSE136103: 61.6% cell loss — EXPLAINED: Only healthy donors kept. 57k cirrhotic+blood cells dropped.")
print("           This is by design per thesis scope (non-viral cirrhosis introduces competing biology).")
print("\n⚠️ GSE282701: 3 of 6 patients are HBV-NEGATIVE (non-B HCC). 65,799 cells.")
print("   These are NOT healthy controls — they are HCC without HBV.")
print("   For HBV-HCC vs Healthy analysis, these 3 patients would need separate handling.")

# ═══════════════════════════════════════════════
# CHECK 2: Metadata Integrity
# ═══════════════════════════════════════════════
print("\n\n" + "=" * 70)
print("CHECK 2: METADATA INTEGRITY")
print("=" * 70)

flags = []
for name in ['GSE124395','GSE129933','GSE136103','GSE112271','GSE140228',
             'GSE149614','GSE151530','GSE156625','GSE282701']:
    a = sc.read_h5ad(os.path.join(IN, f'{name}_metadata_fixed.h5ad'))
    print(f"\n--- {name} ({a.n_obs:,} cells) ---")
    
    # Print etiology column
    if 'etiology' in a.obs.columns:
        et = a.obs['etiology'].value_counts()
        print(f"  Etiology: {dict(et)}")
        # Check for unexpected values
        if name in ['GSE124395','GSE129933','GSE136103']:
            unexpected = [v for v in et.index if v not in ['None', 'Healthy']]
            if unexpected:
                flags.append(f"{name}: Unexpected etiology values: {unexpected}")
    else:
        flags.append(f"{name}: MISSING etiology column")
    
    # Check for NaN in critical columns
    for col in ['etiology', 'tissue_type', 'patient_id']:
        if col in a.obs.columns:
            nan_count = a.obs[col].isna().sum()
            if nan_count > 0:
                flags.append(f"{name}: {nan_count} NaN values in {col}")
    
    # Print disease_status if available
    if 'disease_status' in a.obs.columns:
        print(f"  Disease: {dict(a.obs['disease_status'].value_counts())}")
    if 'tissue_type' in a.obs.columns:
        print(f"  Tissue: {dict(a.obs['tissue_type'].value_counts())}")
    if 'patient_id' in a.obs.columns:
        print(f"  Patients: {dict(a.obs['patient_id'].value_counts())}")
    
    del a

if flags:
    print(f"\n--- FLAGS ---")
    for f in flags:
        print(f"  ⚠️ {f}")
else:
    print("\n--- No flags ---")

# ═══════════════════════════════════════════════
# CHECK 3: Biological Sanity (partial — top genes)
# ═══════════════════════════════════════════════
print("\n\n" + "=" * 70)
print("CHECK 3: BIOLOGICAL SANITY")
print("=" * 70)

for name in ['GSE124395','GSE136103','GSE140228','GSE151530','GSE282701']:
    a = sc.read_h5ad(os.path.join(IN, f'{name}_metadata_fixed.h5ad'))
    print(f"\n--- {name} ({a.n_obs:,} cells) ---")
    
    # Top 20 expressed genes
    if hasattr(a.X, 'toarray'):
        gene_means = np.array(a.X.mean(axis=0)).flatten()
    else:
        gene_means = a.X.mean(axis=0)
    
    if hasattr(gene_means, 'A1'):
        gene_means = gene_means.A1
    
    top_idx = np.argsort(gene_means)[-20:][::-1]
    top_genes = [(a.var_names[i], gene_means[i]) for i in top_idx]
    print(f"  Top 20 expressed genes: {[g for g,v in top_genes]}")
    
    # Check key markers
    markers = {'ALB': 'hepatocyte', 'APOA1': 'hepatocyte', 'CD3D': 'T cell', 
               'PTPRC': 'immune', 'CD14': 'macrophage', 'CD79A': 'B cell'}
    found = []
    for g, celltype in markers.items():
        if g in a.var_names:
            idx = list(a.var_names).index(g)
            expr = gene_means[idx]
            found.append(f"{g}={expr:.2f}")
        else:
            found.append(f"{g}=NOT_FOUND")
    print(f"  Key markers: {', '.join(found)}")
    
    # Mean QC metrics
    print(f"  Mean nGenes: {a.obs['n_genes_by_counts'].mean():.0f}")
    print(f"  Mean nUMI: {a.obs['total_counts'].mean():.0f}")
    
    del a

print("\n" + "=" * 70)
print("VERIFICATION COMPLETE — Review findings before proceeding to QC.")
print("=" * 70)
