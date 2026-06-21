"""
Recover raw integer counts for the two datasets that were distributed as
pre-processed data.

GSE156625 — raw cellranger MTX is on disk. Rebuild .layers["counts"] by
            barcode-mapping the kept cells against the raw matrix.
GSE124395 — Poisson-corrected UMIs from mCEL-Seq2. Round to nearest integer.
            Justification: Poisson UMI correction (Grun et al. 2014) introduces
            sub-integer adjustments to integer UMI counts; rounding recovers
            the underlying count for scVI's ZINB likelihood, consistent with
            standard practice for mCEL-Seq2 atlases.

Inputs:  05_Outputs/doublet_filtered/{GSE156625,GSE124395}_metadata_fixed.h5ad
Outputs: same paths overwritten with raw integer counts in .layers["counts"]
Backups: *_backup_pre_count_recovery.h5ad
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
import scipy.sparse as sp
import scipy.io
import gzip
import shutil
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
FILT = BASE / "05_Outputs/doublet_filtered"

def fix_df(df):
    df.index = pd.Index([str(x) for x in df.index], dtype=object)
    new = {}
    for col in df.columns:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            new[col] = pd.Categorical(
                [str(x) if pd.notna(x) else None for x in s],
                categories=[str(c) for c in s.cat.categories],
                ordered=s.cat.ordered,
            )
        elif pd.api.types.is_string_dtype(s):
            new[col] = pd.Series([str(x) if pd.notna(x) else None for x in s], index=df.index, dtype=object)
        else:
            new[col] = s
    return pd.DataFrame(new, index=df.index)

# ============================================================
# GSE124395 — Poisson-corrected mCEL-Seq2 UMIs → round to integer
# ============================================================
print("\n========== GSE124395 (mCEL-Seq2 Poisson-corrected UMIs) ==========")
f = FILT / "GSE124395_metadata_fixed.h5ad"
bkp = FILT / "GSE124395_metadata_fixed_backup_pre_count_recovery.h5ad"
if not bkp.exists():
    shutil.copy(f, bkp)
    print(f"Backup: {bkp.name}")

a = ad.read_h5ad(f)
print(f"Shape: {a.shape}")
print(f"X type: {type(a.X).__name__}, dtype: {a.X.dtype}")

# Diagnostic: check fractional structure
sample = a.X.data[:50000] if sp.issparse(a.X) else a.X.ravel()[:50000]
frac = sample - np.floor(sample)
print(f"Fractional parts: mean={frac.mean():.4f}, max={frac.max():.4f}, "
      f"% within 0.01 of integer: {(np.minimum(frac, 1-frac) < 0.01).mean()*100:.1f}%")

# Round to nearest non-negative integer
if sp.issparse(a.X):
    a.X.data = np.maximum(0, np.round(a.X.data)).astype(np.int32)
    a.X.eliminate_zeros()
    new_X = a.X
else:
    new_X = np.maximum(0, np.round(np.asarray(a.X))).astype(np.int32)

# Store raw counts in layers
a.layers["counts"] = new_X.copy() if sp.issparse(new_X) else new_X.copy()
print(f"After rounding: max={int(a.layers['counts'].max())}, "
      f"nnz={a.layers['counts'].nnz if sp.issparse(a.layers['counts']) else int((a.layers['counts']>0).sum())}")

# Verify integer
data = a.layers["counts"].data if sp.issparse(a.layers["counts"]) else a.layers["counts"].ravel()
assert np.all(data == np.floor(data)), "Still not integer after rounding"
print("Verified: layers['counts'] is integer.")

# X = raw too (will be replaced by log-normalized in the normalize_all script)
a.X = new_X.astype(np.float32).copy() if sp.issparse(new_X) else new_X.astype(np.float32).copy()
a.obs = fix_df(a.obs); a.var = fix_df(a.var)
a.write_h5ad(f)
print(f"Saved: {f.name}")
del a

# ============================================================
# GSE156625 — rebuild raw counts from cellranger MTX
# ============================================================
print("\n========== GSE156625 (rebuild raw from MTX) ==========")
f = FILT / "GSE156625_metadata_fixed.h5ad"
bkp = FILT / "GSE156625_metadata_fixed_backup_pre_count_recovery.h5ad"
if not bkp.exists():
    shutil.copy(f, bkp)
    print(f"Backup: {bkp.name}")

raw_dir = BASE / "01_Datasets/SC-HCC-GSE156625"
mtx_path = raw_dir / "GSE156625_HCCmatrix.mtx.gz"
bc_path  = raw_dir / "GSE156625_HCCbarcodes.tsv.gz"
gene_path = raw_dir / "GSE156625_HCCgenes.tsv.gz"
print(f"Reading raw MTX from {mtx_path.name} ...")

# Load raw matrix
with gzip.open(mtx_path, 'rb') as fh:
    M_raw = scipy.io.mmread(fh).tocsr()  # genes x cells typically for cellranger
print(f"Raw MTX shape: {M_raw.shape}")

with gzip.open(bc_path, 'rt') as fh:
    raw_barcodes = [line.strip() for line in fh]
with gzip.open(gene_path, 'rt') as fh:
    raw_genes_lines = [line.strip().split('\t') for line in fh]
# gene file may have 1 or 2 columns: id or id\tsymbol
if len(raw_genes_lines[0]) == 1:
    raw_gene_ids = [g[0] for g in raw_genes_lines]
    raw_gene_symbols = raw_gene_ids
else:
    raw_gene_ids = [g[0] for g in raw_genes_lines]
    raw_gene_symbols = [g[1] for g in raw_genes_lines]
print(f"Raw barcodes: {len(raw_barcodes)}, raw genes: {len(raw_gene_ids)}")

# Detect orientation
if M_raw.shape[0] == len(raw_gene_ids) and M_raw.shape[1] == len(raw_barcodes):
    print("Orientation: genes x cells -> transposing to cells x genes")
    M_raw = M_raw.T.tocsr()
elif M_raw.shape[0] == len(raw_barcodes) and M_raw.shape[1] == len(raw_gene_ids):
    print("Orientation: cells x genes (no transpose needed)")
else:
    raise SystemExit(f"Shape mismatch: matrix {M_raw.shape}, barcodes {len(raw_barcodes)}, genes {len(raw_gene_ids)}")

# Verify integer
sample = M_raw.data[:50000]
assert np.all(sample == np.floor(sample)) and sample.min() >= 0, "Raw MTX is not integer!"
print(f"Raw MTX is integer counts. max={int(M_raw.data.max())}, nnz={M_raw.nnz}")

# Load current filtered h5ad
a = ad.read_h5ad(f)
print(f"Filtered h5ad shape: {a.shape}")
print(f"Current obs barcodes (sample): {list(a.obs_names[:3])}")
print(f"Raw MTX barcodes (sample):     {raw_barcodes[:3]}")

# Match barcodes
bc_to_idx = {b: i for i, b in enumerate(raw_barcodes)}
matched = [bc_to_idx.get(b) for b in a.obs_names]
n_matched = sum(x is not None for x in matched)
print(f"Barcode matches: {n_matched}/{a.n_obs}")

if n_matched / a.n_obs < 0.95:
    # Try stripping suffixes
    print("Low match rate — trying with -1 suffix variations")
    bc_to_idx2 = {b.split('-')[0]: i for i, b in enumerate(raw_barcodes)}
    matched = [bc_to_idx.get(b) or bc_to_idx2.get(b.split('-')[0]) for b in a.obs_names]
    n_matched = sum(x is not None for x in matched)
    print(f"After suffix-strip: {n_matched}/{a.n_obs}")
    if n_matched / a.n_obs < 0.95:
        raise SystemExit(f"Cannot match enough barcodes (only {n_matched}/{a.n_obs})")

# Subset raw matrix to our cells
cell_idx = np.array([m if m is not None else -1 for m in matched])
valid = cell_idx >= 0
if not valid.all():
    print(f"WARNING: {(~valid).sum()} cells unmatched — dropping them")
    a = a[valid, :].copy()
    cell_idx = cell_idx[valid]

raw_subset = M_raw[cell_idx, :].tocsr()
print(f"Raw subset shape: {raw_subset.shape}")

# Match genes — current var has gene symbols (or IDs?)
print(f"Current var (sample): {list(a.var_names[:3])}")
print(f"Raw gene symbols (sample): {raw_gene_symbols[:3]}")
print(f"Raw gene IDs (sample): {raw_gene_ids[:3]}")

# Build mapping from current var_names to raw matrix columns
# Try symbol match first, then ID match
sym_to_idx = {s: i for i, s in enumerate(raw_gene_symbols)}
id_to_idx  = {g: i for i, g in enumerate(raw_gene_ids)}
gene_matches = []
n_sym, n_id, n_miss = 0, 0, 0
for g in a.var_names:
    if g in sym_to_idx:
        gene_matches.append(sym_to_idx[g]); n_sym += 1
    elif g in id_to_idx:
        gene_matches.append(id_to_idx[g]);  n_id += 1
    else:
        gene_matches.append(-1); n_miss += 1
print(f"Gene mapping: by_symbol={n_sym}, by_id={n_id}, missing={n_miss}")

if n_miss / a.n_vars > 0.05:
    raise SystemExit(f"Too many genes unmatched ({n_miss}/{a.n_vars})")

gene_idx = np.array(gene_matches)
# Build final matrix: cells x current_var_order
# For missing genes, fill with zeros
n_cells = raw_subset.shape[0]
n_genes_current = len(gene_matches)

# Reorder columns; for missing genes, use a zero column
present_mask = gene_idx >= 0
present_cols = gene_idx[present_mask]
# Construct full matrix in the order of a.var_names
final_M = sp.lil_matrix((n_cells, n_genes_current), dtype=np.int32)
if present_mask.all():
    final_M = raw_subset[:, present_cols].astype(np.int32)
else:
    sub = raw_subset[:, present_cols].astype(np.int32).tocsc()
    target_cols = np.where(present_mask)[0]
    final_M_csc = sp.lil_matrix((n_cells, n_genes_current), dtype=np.int32).tocsc()
    # Use COO assembly for speed
    coo = sub.tocoo()
    new_col = target_cols[coo.col]
    final_M = sp.coo_matrix((coo.data, (coo.row, new_col)), shape=(n_cells, n_genes_current)).tocsr()

# Assert integer
assert np.all(final_M.data == np.floor(final_M.data))
print(f"Rebuilt raw counts: shape={final_M.shape}, nnz={final_M.nnz}, max={int(final_M.data.max())}")

# Store in layers["counts"] and X
a.layers["counts"] = final_M.copy()
a.X = final_M.astype(np.float32).copy()

a.obs = fix_df(a.obs); a.var = fix_df(a.var)
a.write_h5ad(f)
print(f"Saved: {f.name}")
print("\nDONE.")
