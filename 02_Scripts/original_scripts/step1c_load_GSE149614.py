"""Load GSE149614 — dense matrix (may take 10+ minutes to parse)"""
import scanpy as sc, pandas as pd, numpy as np, os, warnings
from scipy import sparse
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit_dir = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit_dir, "01_Datasets")
OUT = os.path.join(os.path.dirname(BASE), "05_Outputs", "step1_loaded")

d = os.path.join(BASE, "SC-HCC-GSE149614")
print("Loading GSE149614 dense count matrix...")
import time
t0 = time.time()

df = pd.read_csv(
    os.path.join(d, "GSE149614_HCC.scRNAseq.S71915.count.txt.gz"),
    sep='\t',
    index_col=0
)
t1 = time.time()
print(f"  CSV loaded: {df.shape[1]} cells x {df.shape[0]} genes in {t1-t0:.0f}s")

adata = sc.AnnData(sparse.csr_matrix(df.T.values.astype(np.float32)))
t2 = time.time()
print(f"  Converted to sparse in {t2-t1:.0f}s")

adata.var_names = df.index.tolist()
adata.obs_names = df.columns.tolist()

meta = pd.read_csv(os.path.join(d, "GSE149614_HCC.metadata.updated.txt.gz"), sep='\t')
for col in ['patient', 'virus', 'site', 'stage']:
    if col in meta.columns:
        adata.obs[col] = meta[col].values

adata.layers["counts"] = adata.X.copy()

sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
t3 = time.time()
print(f"  QC metrics done in {t3-t2:.0f}s")

print(f"  Total: {adata.n_obs} cells x {adata.n_vars} genes")
print(f"  HBV+: {(meta['virus']=='HBV').sum()}")
print(f"  Median genes/cell: {adata.obs['n_genes_by_counts'].median():.0f}")

adata.write(os.path.join(OUT, "GSE149614_loaded.h5ad"))
print(f"  Saved: {os.path.join(OUT, 'GSE149614_loaded.h5ad')} (total time: {time.time()-t0:.0f}s)")
print("✅ GSE149614 loaded successfully.")
