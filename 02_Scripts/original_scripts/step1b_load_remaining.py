"""Step 1b — Load remaining datasets 6-9 (GSE149614, 151530, 156625, 282701)"""
import scanpy as sc, pandas as pd, numpy as np, os, gzip, warnings
from scipy import sparse
from scipy.io import mmread
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit_dir = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit_dir, "01_Datasets")
OUT = os.path.join(os.path.dirname(BASE), "05_Outputs", "step1_loaded")

# ═══════════ 6. GSE149614 ═══════════
print("6. GSE149614 | Lu 2022 | HBV-HCC")
d = os.path.join(BASE, "SC-HCC-GSE149614")
print("  Loading dense count matrix (this may take a moment)...")
df = pd.read_csv(os.path.join(d, "GSE149614_HCC.scRNAseq.S71915.count.txt.gz"), sep='\t', index_col=0)
print(f"  Loaded: {df.shape[1]} cells x {df.shape[0]} genes")
adata = sc.AnnData(sparse.csr_matrix(df.T.values.astype(np.float32)))
adata.var_names = df.index.tolist()
adata.obs_names = df.columns.tolist()
meta = pd.read_csv(os.path.join(d, "GSE149614_HCC.metadata.updated.txt.gz"), sep='\t')
for col in ['patient', 'virus', 'site', 'stage']:
    if col in meta.columns: adata.obs[col] = meta[col].values
adata.layers["counts"] = adata.X.copy()
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"  Total: {adata.n_obs} cells | HBV+: {(meta['virus']=='HBV').sum()} | Median genes: {adata.obs['n_genes_by_counts'].median():.0f}")
adata.write(os.path.join(OUT, "GSE149614_loaded.h5ad"))
del adata, df, meta

# ═══════════ 7. GSE151530 ═══════════
print("\n7. GSE151530 | Ma 2021 | HBV-HCC")
d = os.path.join(BASE, "SC-HCC-GSE151530")
adata = sc.read_10x_mtx(d)
meta7 = pd.read_csv(os.path.join(d, "GSE151530_Info.txt.gz"), sep='\t')
bc_clean = adata.obs_names.str.replace('-1$', '', regex=True)
bc_to_sample = dict(zip(meta7['Cell'], meta7['Sample']))
matched = sum(1 for b in bc_clean if b in bc_to_sample)
print(f"  Cells matched to metadata: {matched}/{adata.n_obs}")
adata.obs['sample_id'] = [bc_to_sample.get(b, "Unknown") for b in bc_clean]
adata.obs['patient_id'] = adata.obs['sample_id'].str.replace(r'[a-z]$', '', regex=True)
adata.layers["counts"] = adata.X.copy()
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"  Total: {adata.n_obs} cells | Median genes: {adata.obs['n_genes_by_counts'].median():.0f}")
adata.write(os.path.join(OUT, "GSE151530_loaded.h5ad"))
del adata, meta7

# ═══════════ 8. GSE156625 ═══════════
print("\n8. GSE156625 | Sharma 2020 | HBV-HCC")
d = os.path.join(BASE, "SC-HCC-GSE156625")
mtx_path = os.path.join(d, "matrix.mtx.gz")
bc_path = os.path.join(d, "barcodes.tsv.gz")
ft_path = os.path.join(d, "features.tsv.gz")
mat = mmread(mtx_path).T.tocsr()
bcs = [l.strip() for l in gzip.open(bc_path, 'rt').readlines()]
fts = pd.read_csv(ft_path, sep='\t', header=None)
gene_names = fts.iloc[:, 1].tolist() if fts.shape[1] >= 2 else fts.iloc[:, 0].tolist()
adata = sc.AnnData(mat)
adata.obs_names = bcs
adata.var_names = gene_names
adata.layers["counts"] = adata.X.copy()
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"  Total: {adata.n_obs} cells | Median genes: {adata.obs['n_genes_by_counts'].median():.0f}")
adata.write(os.path.join(OUT, "GSE156625_loaded.h5ad"))
del adata

# ═══════════ 9. GSE282701 ═══════════
print("\n9. GSE282701 | Liu 2025 | HBV-HCC")
d = os.path.join(BASE, "SC-HCC-GSE282701")
gsms = sorted([f for f in os.listdir(d) if f.endswith("_matrix.mtx.gz")])
adatas = []
for g in gsms:
    prefix = g.replace("_matrix.mtx.gz", "")
    mtx_path2 = os.path.join(d, g)
    bc_path2 = os.path.join(d, prefix + "_barcodes.tsv.gz")
    ft_path2 = os.path.join(d, prefix + "_features.tsv.gz")
    mat2 = mmread(mtx_path2).T.tocsr()
    bcs2 = [l.strip() for l in gzip.open(bc_path2, 'rt').readlines()]
    fts2 = pd.read_csv(ft_path2, sep='\t', header=None)
    gn = fts2.iloc[:, 1].tolist() if fts2.shape[1] >= 2 else fts2.iloc[:, 0].tolist()
    a = sc.AnnData(mat2)
    a.obs_names = bcs2
    a.var_names = gn
    a.obs['patient_id'] = prefix.split('_')[1][:3]
    a.obs['tissue'] = 'Tumor' if 'T' in prefix.split('_')[1] else 'Para-tumor'
    adatas.append(a)
adata = sc.concat(adatas, join='outer')
print(f"  Total: {adata.n_obs} cells x {adata.n_vars} genes")
adata.layers["counts"] = adata.X.copy()
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"  Median genes/cell: {adata.obs['n_genes_by_counts'].median():.0f}")
adata.write(os.path.join(OUT, "GSE282701_loaded.h5ad"))

print("\n✅ Step 1b complete. All datasets loaded.")
print(f"Saved to: {OUT}/")
