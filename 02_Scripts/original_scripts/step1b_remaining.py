"""Step 1b — Load datasets 7-9 only (skip dense GSE149614)"""
import scanpy as sc, pandas as pd, numpy as np, os, gzip, warnings
from scipy.io import mmread
warnings.filterwarnings('ignore')
np.random.seed(42)
_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit_dir = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit_dir, "01_Datasets")
OUT = os.path.join(os.path.dirname(BASE), "05_Outputs", "step1_loaded")

# ═══ 7. GSE151530 ═══
print("7. GSE151530")
d = os.path.join(BASE, "SC-HCC-GSE151530")
mat = mmread(os.path.join(d, "matrix.mtx.gz")).T.tocsr()
bcs = [l.strip() for l in gzip.open(os.path.join(d, "barcodes.tsv.gz"), 'rt').readlines()]
# Use genes.tsv (old 10x format)
fts = pd.read_csv(os.path.join(d, "genes.tsv.gz"), sep='\t', header=None)
gn = fts.iloc[:, 1].tolist() if fts.shape[1] >= 2 else fts.iloc[:, 0].tolist()
a = sc.AnnData(mat)
a.obs_names = bcs; a.var_names = gn
m = pd.read_csv(os.path.join(d, "GSE151530_Info.txt.gz"), sep='\t')
bc = [b.split('-')[0] for b in bcs]
b2s = dict(zip(m['Cell'], m['Sample']))
a.obs['sample_id'] = [b2s.get(b, "Unknown") for b in bc]
a.obs['patient_id'] = a.obs['sample_id'].str.replace(r'[a-z]$', '', regex=True)
a.layers["counts"] = a.X.copy()
print(f"  {a.n_obs} cells | {a.n_vars} genes")
a.write(os.path.join(OUT, "GSE151530_loaded.h5ad"))
del a

# ═══ 8. GSE156625 ═══
print("8. GSE156625")
d = os.path.join(BASE, "SC-HCC-GSE156625")
# Load H5AD (it has raw counts in raw.X)
a = sc.read_h5ad(os.path.join(d, "GSE156625_HCCscanpyobj.h5ad"))
# Check if raw counts exist
if a.raw is not None:
  print(f"  Raw counts found: {a.raw.shape[0]} cells x {a.raw.shape[1]} genes")
  # Create new object with full raw counts
  raw_adata = sc.AnnData(a.raw.X.copy())
  raw_adata.var_names = a.raw.var_names
  raw_adata.obs_names = a.obs_names
  raw_adata.obs = a.obs.copy()
  raw_adata.layers["counts"] = raw_adata.X.copy()
  a = raw_adata
  del raw_adata
else:
    a.layers["counts"] = a.X.copy()
print(f"  {a.n_obs} cells | {a.n_vars} genes (from H5AD)")
a.write(os.path.join(OUT, "GSE156625_loaded.h5ad"))
del a

# ═══ 9. GSE282701 ═══
print("9. GSE282701")
d = os.path.join(BASE, "SC-HCC-GSE282701")
gsms = sorted([f for f in os.listdir(d) if f.endswith("_matrix.mtx.gz")])
adatas = []
for g in gsms:
    p = g.replace("_matrix.mtx.gz", "")
    mat2 = mmread(os.path.join(d, g)).T.tocsr()
    bcs2 = [l.strip() for l in gzip.open(os.path.join(d, p + "_barcodes.tsv.gz"), 'rt').readlines()]
    fts2 = pd.read_csv(os.path.join(d, p + "_features.tsv.gz"), sep='\t', header=None)
    gn2 = fts2.iloc[:, 1].tolist() if fts2.shape[1] >= 2 else fts2.iloc[:, 0].tolist()
    seen = {}; deduped = []
    for gn in gn2:
        if gn in seen: seen[gn] += 1; deduped.append(f"{gn}_{seen[gn]}")
        else: seen[gn] = 0; deduped.append(gn)
    a2 = sc.AnnData(mat2)
    a2.obs_names = bcs2; a2.var_names = deduped
    a2.obs['patient_id'] = p.split('_')[1][:3]
    a2.obs['tissue'] = 'Tumor' if 'T' in p.split('_')[1] else 'Para-tumor'
    adatas.append(a2)
a = sc.concat(adatas, join='outer')
a.layers["counts"] = a.X.copy()
print(f"  {a.n_obs} cells | {a.n_vars} genes")
a.write(os.path.join(OUT, "GSE282701_loaded.h5ad"))

print("\n✅ Done. GSE149614 still pending (dense matrix — run separately).")
