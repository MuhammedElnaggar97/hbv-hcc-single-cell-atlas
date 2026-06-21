"""
INVENTORY PASS — Metadata audit for all 9 datasets.
Prints all clinical columns, unique values, and proposed filtering criteria.
NO modifications to data. NO deletions.
"""
import scanpy as sc, pandas as pd, numpy as np, os, warnings
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
IN = os.path.join(_desk, _edit, '05_Outputs', 'step1_loaded')
OUT = os.path.join(_desk, _edit, '05_Outputs', 'metadata_filtered')
os.makedirs(OUT, exist_ok=True)

datasets = [
    ("GSE124395", "Healthy (mCEL-Seq2)", "Healthy control"),
    ("GSE129933", "Healthy (10x)", "Healthy control"),
    ("GSE136103", "Healthy + Cirrhotic (10x)", "Non-cancer control"),
    ("GSE112271", "HBV-HCC (10x)", "HBV-HCC"),
    ("GSE140228", "HBV-HCC (10x)", "HBV-HCC"),
    ("GSE149614", "HCC mixed (10x)", "HCC (mixed etiology)"),
    ("GSE151530", "HCC mixed (10x)", "HCC (mixed etiology)"),
    ("GSE156625", "HCC (10x)", "HBV-HCC + others"),
    ("GSE282701", "HBV-HCC (SeekOne)", "HBV-HCC"),
]

for name, desc, role in datasets:
    print("\n" + "=" * 70)
    print(f"{name} — {desc}")
    print(f"Role in atlas: {role}")
    print("=" * 70)
    
    a = sc.read_h5ad(os.path.join(IN, f"{name}_loaded.h5ad"))
    
    # Get all obs columns
    obs_cols = list(a.obs.columns)
    print(f"\nTotal cells: {a.n_obs:,}")
    print(f"Obs columns ({len(obs_cols)}): {obs_cols}")
    
    # For each column, show unique values and counts
    for col in obs_cols:
        try:
            if pd.api.types.is_categorical_dtype(a.obs[col]) or a.obs[col].dtype == 'object':
                if a.obs[col].nunique() < 30:
                    vc = a.obs[col].value_counts()
                    print(f"\n  {col}:")
                    for val, cnt in vc.items():
                        pct = cnt / a.n_obs * 100
                        print(f"    {str(val)[:60]}: {cnt:,} ({pct:.1f}%)")
                else:
                    print(f"\n  {col}: {a.obs[col].nunique()} unique values (too many to list)")
            else:
                print(f"\n  {col}: {a.obs[col].nunique()} unique values, "
                      f"range {float(a.obs[col].min()):.2f} to {float(a.obs[col].max()):.2f}")
        except Exception as e:
            print(f"\n  {col}: could not display ({e})")
    
    del a

print("\n" + "=" * 70)
print("INVENTORY COMPLETE — No data was modified or deleted.")
print("=" * 70)
