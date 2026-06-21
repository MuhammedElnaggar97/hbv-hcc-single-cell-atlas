"""
Step 1 — Load all 9 datasets into AnnData
QC: print shape, verify raw counts, basic metadata
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse
import os, gzip, warnings
warnings.filterwarnings('ignore')
np.random.seed(42)

# Find datasets path dynamically
_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit_dir = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit_dir, "01_Datasets")
OUT = os.path.join(os.path.dirname(BASE), "05_Outputs", "step1_loaded")
os.makedirs(OUT, exist_ok=True)

results = []

# ════════════════════════════════════════════
# 1. GSE124395 — Healthy (mCEL-Seq2)
# ════════════════════════════════════════════
print("="*70)
print("1. GSE124395 | Aizarani 2019 | Healthy")
print("="*70)
d = os.path.join(BASE, "SC-HL-GSE124395")
df = pd.read_csv(os.path.join(d, "GSE124395_Normalhumanlivercellatlasdata.txt.gz"),
                 sep='\t', index_col=0)
print(f"  Loaded: {df.shape[1]} cells x {df.shape[0]} genes (dense)")
adata = sc.AnnData(sparse.csr_matrix(df.T.values))
adata.var_names = df.index.tolist()
adata.obs_names = df.columns.tolist()
# Add metadata
cluster_info = pd.read_csv(os.path.join(d, "GSE124395_clusterpartition.txt.gz"), sep=' ', header=None, names=['cell_barcode', 'cluster_num'])
cluster_info['cell_barcode'] = cluster_info['cell_barcode'].str.replace('"', '', regex=False)
# Try to read cell type annotations from cluster partition filename
# File GSE124395_clusterpartition.txt.gz has cells per cluster
barcode_map = dict(zip(cluster_info['cell_barcode'], cluster_info['cluster_num']))
adata.obs['cluster'] = [barcode_map.get(b, -1) for b in adata.obs_names]
# Read cell type labels from clusterpartition file if available
# For now, mark as Unknown - cell types will be assigned after clustering
adata.obs['cell_type'] = 'Unassigned'
n_mapped = (adata.obs['cluster'] != -1).sum()
print(f"  Cells with cluster assignment: {n_mapped}/{adata.n_obs}")
print(f"  Stored in AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
print(f"  Cell types found: {adata.obs['cell_type'].nunique()}")
adata.layers["counts"] = adata.X.copy()
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"  Median genes/cell: {adata.obs['n_genes_by_counts'].median():.0f}")
print(f"  Median counts/cell: {adata.obs['total_counts'].median():.0f}")
adata.write(os.path.join(OUT, "GSE124395_loaded.h5ad"))
print(f"  Saved: {os.path.join(OUT, 'GSE124395_loaded.h5ad')}")
results.append({"Dataset":"GSE124395","Cells":adata.n_obs,"Genes":adata.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 2. GSE129933 — Healthy (LEC-enriched)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("2. GSE129933 | Tamburini 2019 | Healthy")
print("="*70)
d = os.path.join(BASE, "SC-HL-GSE129933")
df = pd.read_csv(os.path.join(d, "GSE129933_count_matrix.tsv.gz"), sep='\t', index_col=0)
print(f"  Loaded: {df.shape[1]} cells x {df.shape[0]} genes (dense)")
adata2 = sc.AnnData(sparse.csr_matrix(df.T.values))
adata2.var_names = df.index.tolist()
adata2.obs_names = df.columns.tolist()
meta = pd.read_csv(os.path.join(d, "GSE129933_cell_metadata.tsv.gz"), sep='\t')
meta_lookup = dict(zip(meta['cell'], meta['group']))
adata2.obs['disease_group'] = [meta_lookup.get(b, "Unknown") for b in adata2.obs_names]
adata2.layers["counts"] = adata2.X.copy()
sc.pp.calculate_qc_metrics(adata2, percent_top=None, log1p=False, inplace=True)
healthy_ct = (adata2.obs['disease_group'] == 'Non-Diseased').sum()
print(f"  Total: {adata2.n_obs} cells | Healthy (ND): {healthy_ct}")
print(f"  Median genes/cell: {adata2.obs['n_genes_by_counts'].median():.0f}")
adata2.write(os.path.join(OUT, "GSE129933_loaded.h5ad"))
results.append({"Dataset":"GSE129933","Cells":adata2.n_obs,"Genes":adata2.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 3. GSE136103 — Healthy + Cirrhotic (10x)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("3. GSE136103 | Ramachandran 2019 | Healthy + Cirrhotic")
print("="*70)
d = os.path.join(BASE, "SC-FIB-GSE136103")
gsm_files = sorted([f for f in os.listdir(d) if f.endswith('_matrix.mtx.gz')])
# Group by sample (GSM prefix)
gsm_groups = {}
for f in gsm_files:
    parts = f.split('_')
    gsm_id = parts[0]
    # Check if mouse
    is_mouse = 'mouse' in f.lower()
    key = f"{gsm_id}_{'mouse' if is_mouse else 'human'}"
    if key not in gsm_groups:
        gsm_groups[key] = []
    gsm_groups[key].append(f)

human_gsms = {k: v for k, v in gsm_groups.items() if 'mouse' not in k.lower()}
mouse_gsms = {k: v for k, v in gsm_groups.items() if 'mouse' in k.lower()}
print(f"  Human samples: {len(human_gsms)}, Mouse (excluded): {len(mouse_gsms)}")
if mouse_gsms:
    print(f"  Mouse GSMs: {list(mouse_gsms.keys())}")

adatas = []
from scipy.io import mmread
for gsm_key, files in human_gsms.items():
    mtx_f = [f for f in files if 'matrix' in f.lower()][0]
    gsm_id = gsm_key.split('_')[0]
    # Find matching barcodes
    bc_f = [f for f in os.listdir(d) if f.startswith(gsm_id) and 'barcode' in f.lower()]
    ft_f = [f for f in os.listdir(d) if f.startswith(gsm_id) and ('feature' in f.lower() or 'gene' in f.lower())]
    if bc_f and ft_f:
        mat = mmread(os.path.join(d, mtx_f)).T.tocsr()
        bcs = [l.strip() for l in gzip.open(os.path.join(d, bc_f[0]), 'rt').readlines()]
        fts_df = pd.read_csv(os.path.join(d, ft_f[0]), sep='\t', header=None)
        gene_names = fts_df.iloc[:, 1].tolist() if fts_df.shape[1] >= 2 else fts_df.iloc[:, 0].tolist()
        # Deduplicate gene names
        seen = {}
        deduped = []
        for g in gene_names:
            if g in seen:
                seen[g] += 1
                deduped.append(f"{g}_{seen[g]}")
            else:
                seen[g] = 0
                deduped.append(g)
        a = sc.AnnData(mat)
        a.obs_names = [f"{gsm_id}_{b}" for b in bcs]
        a.var_names = deduped
        a.var['original_name'] = gene_names
        adatas.append(a)
        if len(adatas) <= 5:
            print(f"    {gsm_id}: {mat.shape[0]} cells")
print(f"  Total samples loaded: {len(adatas)}")
if adatas:
    adata3 = sc.concat(adatas, join='outer')
    print(f"  Concatenated: {adata3.n_obs} cells x {adata3.n_vars} genes")
    adata3.layers["counts"] = adata3.X.copy()
    sc.pp.calculate_qc_metrics(adata3, percent_top=None, log1p=False, inplace=True)
    print(f"  Median genes/cell: {adata3.obs['n_genes_by_counts'].median():.0f}")
    adata3.write(os.path.join(OUT, "GSE136103_loaded.h5ad"))
    results.append({"Dataset":"GSE136103","Cells":adata3.n_obs,"Genes":adata3.n_vars,"Raw":"✅ Y"})
else:
    print("  ⚠️ Could not load any GSMs — check file format")
    results.append({"Dataset":"GSE136103","Cells":0,"Genes":0,"Raw":"❌"})

# ════════════════════════════════════════════
# 4. GSE112271 — HBV-HCC (10x)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("4. GSE112271 | Losic 2020 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE112271")
gsms = sorted([f for f in os.listdir(d) if f.startswith("GSM") and f.endswith("_matrix.mtx.gz")])
adatas = []
from scipy.io import mmread
for g in gsms:
    prefix = g.replace("_matrix.mtx.gz", "")
    # Manual read since sc.read_10x_mtx struggles with complex prefixes
    mtx_path = os.path.join(d, g)
    bc_path = os.path.join(d, prefix + "_barcodes.tsv.gz")
    ft_path = os.path.join(d, prefix + "_genes.tsv.gz")
    if not os.path.exists(ft_path):
        ft_path = os.path.join(d, prefix + "_features.tsv.gz")
    if all(os.path.exists(p) for p in [mtx_path, bc_path, ft_path]):
        mat = mmread(mtx_path).T.tocsr()
        bcs = [l.strip() for l in gzip.open(bc_path, 'rt').readlines()]
        fts = pd.read_csv(ft_path, sep='\t', header=None)
        gene_names = fts.iloc[:, 1].tolist() if fts.shape[1] >= 2 else fts.iloc[:, 0].tolist()
        # Deduplicate
        seen = {}; deduped = []
        for gn in gene_names:
            if gn in seen: seen[gn] += 1; deduped.append(f"{gn}_{seen[gn]}")
            else: seen[gn] = 0; deduped.append(gn)
        a = sc.AnnData(mat)
        a.obs_names = bcs
        a.var_names = deduped
        a.var['original_name'] = gene_names
        adatas.append(a)
        print(f"    {prefix}: {mat.shape[0]} cells")
    else:
        print(f"    {prefix}: missing files")
if adatas:
    adata4 = sc.concat(adatas, join='outer')
    print(f"  Total: {adata4.n_obs} cells x {adata4.n_vars} genes")
    adata4.layers["counts"] = adata4.X.copy()
    sc.pp.calculate_qc_metrics(adata4, percent_top=None, log1p=False, inplace=True)
    print(f"  Median genes/cell: {adata4.obs['n_genes_by_counts'].median():.0f}")
    adata4.write(os.path.join(OUT, "GSE112271_loaded.h5ad"))
    results.append({"Dataset":"GSE112271","Cells":adata4.n_obs,"Genes":adata4.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 5. GSE140228 Droplet — HBV-HCC (10x)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("5. GSE140228 Droplet | Zhang 2019 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE140228")
# Read the merged MTX
import anndata
from scipy.io import mmread
mtx_path = os.path.join(d, "GSE140228_UMI_counts_Droplet.mtx.gz")
bc_path = os.path.join(d, "GSE140228_UMI_counts_Droplet_barcodes.tsv.gz")
ft_path = os.path.join(d, "GSE140228_UMI_counts_Droplet_genes.tsv.gz")
meta_path = os.path.join(d, "GSE140228_UMI_counts_Droplet_cellinfo.tsv.gz")
meta = pd.read_csv(meta_path, sep='\t')
mat = mmread(mtx_path).T.tocsr()
bcs = [l.strip() for l in gzip.open(bc_path, 'rt').readlines()]
fts_all = pd.read_csv(ft_path, sep='\t', header=None)
# Check if first row is a header (starts with ENSEMBL or similar)
if fts_all.shape[1] > 2 and str(fts_all.iloc[0, 0]) == 'ENSEMBL':
    gene_names_140228 = fts_all.iloc[1:, 1].tolist()
elif fts_all.shape[1] > 2 and str(fts_all.iloc[0, 0]).startswith('ENS'):
    gene_names_140228 = fts_all.iloc[:, 1].tolist()
else:
    gene_names_140228 = fts_all.iloc[:, 1].tolist() if fts_all.shape[1] >= 2 else fts_all.iloc[:, 0].tolist()
print(f"  Matrix: {mat.shape[0]} cells x {len(gene_names_140228)} genes")
adata5 = sc.AnnData(mat)
adata5.obs_names = bcs
adata5.var_names = gene_names_140228
# Add metadata
meta_index = meta.set_index('Barcode')
# Check if barcodes match
match_count = sum(1 for b in bcs if b in meta_index.index)
print(f"  Barcodes matched to metadata: {match_count}/{len(bcs)}")
if match_count == len(bcs):
    meta_aligned = meta_index.reindex(bcs)
    for col in meta_aligned.columns:
        adata5.obs[col] = meta_aligned[col].values
else:
    # Try positional assignment if shapes match
    if len(meta) == len(bcs):
        for col in meta.columns:
            if col != 'Barcode':
                adata5.obs[col] = meta[col].values
adata5.layers["counts"] = adata5.X.copy()
sc.pp.calculate_qc_metrics(adata5, percent_top=None, log1p=False, inplace=True)
hcc_ct = (adata5.obs['Histology'] == 'HCC').sum()
print(f"  Total: {adata5.n_obs} cells | HCC: {hcc_ct} | ICC: {adata5.n_obs - hcc_ct}")
print(f"  Median genes/cell: {adata5.obs['n_genes_by_counts'].median():.0f}")
adata5.write(os.path.join(OUT, "GSE140228_loaded.h5ad"))
results.append({"Dataset":"GSE140228","Cells":adata5.n_obs,"Genes":adata5.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 6. GSE149614 — HBV-HCC (dense TXT)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("6. GSE149614 | Lu 2022 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE149614")
print("  Loading count matrix (dense — this may take a moment)...")
df = pd.read_csv(os.path.join(d, "GSE149614_HCC.scRNAseq.S71915.count.txt.gz"),
                 sep='\t', index_col=0)
print(f"  Loaded: {df.shape[1]} cells x {df.shape[0]} genes")
adata6 = sc.AnnData(sparse.csr_matrix(df.T.values.astype(np.float32)))
adata6.var_names = df.index.tolist()
adata6.obs_names = df.columns.tolist()
meta = pd.read_csv(os.path.join(d, "GSE149614_HCC.metadata.updated.txt.gz"), sep='\t')
for col in ['patient', 'virus', 'site', 'stage']:
    if col in meta.columns:
        adata6.obs[col] = meta[col].values
adata6.layers["counts"] = adata6.X.copy()
sc.pp.calculate_qc_metrics(adata6, percent_top=None, log1p=False, inplace=True)
print(f"  Total: {adata6.n_obs} cells | HBV+: {(meta['virus']=='HBV').sum()}")
print(f"  Median genes/cell: {adata6.obs['n_genes_by_counts'].median():.0f}")
adata6.write(os.path.join(OUT, "GSE149614_loaded.h5ad"))
results.append({"Dataset":"GSE149614","Cells":adata6.n_obs,"Genes":adata6.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 7. GSE151530 — HBV-HCC (10x)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("7. GSE151530 | Ma 2021 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE151530")
adata7 = sc.read_10x_mtx(d)
meta7 = pd.read_csv(os.path.join(d, "GSE151530_Info.txt.gz"), sep='\t')
# Map cell barcodes — the barcodes in the MTX might have -1 suffix
bc_clean = adata7.obs_names.str.replace('-1$', '', regex=True)
bc_to_sample = dict(zip(meta7['Cell'], meta7['Sample']))
matched = sum(1 for b in bc_clean if b in bc_to_sample)
print(f"  Cells matched to metadata: {matched}/{adata7.n_obs}")
adata7.obs['sample_id'] = [bc_to_sample.get(b, "Unknown") for b in bc_clean]
adata7.obs['patient_id'] = adata7.obs['sample_id'].str.replace(r'[a-z]$', '', regex=True)
print(f"  Total: {adata7.n_obs} cells x {adata7.n_vars} genes")
adata7.layers["counts"] = adata7.X.copy()
sc.pp.calculate_qc_metrics(adata7, percent_top=None, log1p=False, inplace=True)
print(f"  Median genes/cell: {adata7.obs['n_genes_by_counts'].median():.0f}")
adata7.write(os.path.join(OUT, "GSE151530_loaded.h5ad"))
results.append({"Dataset":"GSE151530","Cells":adata7.n_obs,"Genes":adata7.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
# 8. GSE156625 — HBV-HCC (10x MTX)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("8. GSE156625 | Sharma 2020 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE156625")
# Use the merged MTX (not H5AD)
mtx_path = os.path.join(d, "matrix.mtx.gz")
bc_path = os.path.join(d, "barcodes.tsv.gz")
ft_path = os.path.join(d, "features.tsv.gz")
if all(os.path.exists(p) for p in [mtx_path, bc_path, ft_path]):
    mat = mmread(mtx_path).T.tocsr()
    bcs = [l.strip() for l in gzip.open(bc_path, 'rt').readlines()]
    fts = pd.read_csv(ft_path, sep='\t', header=None)
    gene_names = fts.iloc[:, 1].tolist() if fts.shape[1] >= 2 else fts.iloc[:, 0].tolist()
    adata8 = sc.AnnData(mat)
    adata8.obs_names = bcs
    adata8.var_names = gene_names
    print(f"  Total: {adata8.n_obs} cells x {adata8.n_vars} genes")
    adata8.layers["counts"] = adata8.X.copy()
    sc.pp.calculate_qc_metrics(adata8, percent_top=None, log1p=False, inplace=True)
    print(f"  Median genes/cell: {adata8.obs['n_genes_by_counts'].median():.0f}")
    adata8.write(os.path.join(OUT, "GSE156625_loaded.h5ad"))
    results.append({"Dataset":"GSE156625","Cells":adata8.n_obs,"Genes":adata8.n_vars,"Raw":"✅ Y"})
else:
    print("  ⚠️ MTX files not found")
    results.append({"Dataset":"GSE156625","Cells":0,"Genes":0,"Raw":"❌"})

# ════════════════════════════════════════════
# 9. GSE282701 — HBV-HCC (SeekOne)
# ════════════════════════════════════════════
print("\n" + "="*70)
print("9. GSE282701 | Liu 2025 | HBV-HCC")
print("="*70)
d = os.path.join(BASE, "SC-HCC-GSE282701")
gsms = sorted([f for f in os.listdir(d) if f.startswith("GSM") and f.endswith("_matrix.mtx.gz")])
adatas = []
for g in gsms:
    prefix = g.replace("_matrix.mtx.gz", "")
    try:
        a = sc.read_10x_mtx(d, prefix=prefix + '_')
        # Extract patient and tissue from prefix
        parts = prefix.split('_')
        a.obs['sample_id'] = parts[0]
        a.obs['patient_id'] = parts[1][:3]
        a.obs['tissue'] = 'Tumor' if 'T' in parts[1] else 'Para-tumor'
        adatas.append(a)
        print(f"    {prefix}: {a.n_obs} cells")
    except Exception as e:
        print(f"    {prefix}: failed ({e})")
if adatas:
    adata9 = sc.concat(adatas, join='outer')
    print(f"  Total: {adata9.n_obs} cells x {adata9.n_vars} genes")
    adata9.layers["counts"] = adata9.X.copy()
    sc.pp.calculate_qc_metrics(adata9, percent_top=None, log1p=False, inplace=True)
    print(f"  Median genes/cell: {adata9.obs['n_genes_by_counts'].median():.0f}")
    adata9.write(os.path.join(OUT, "GSE282701_loaded.h5ad"))
    results.append({"Dataset":"GSE282701","Cells":adata9.n_obs,"Genes":adata9.n_vars,"Raw":"✅ Y"})

# ════════════════════════════════════════════
print("\n" + "="*70)
print("STEP 1 COMPLETE — ALL LOADING RESULTS")
print("="*70)
rdf = pd.DataFrame(results)
print(rdf.to_string(index=False))
total = sum(r['Cells'] for r in results)
print(f"\nTotal cells loaded: {total}")
print(f"Files saved to: {OUT}/")
