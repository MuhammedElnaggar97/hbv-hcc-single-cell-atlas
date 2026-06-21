import os
import gc
import numpy as np
import scipy.sparse
import scanpy as sc
from scipy.stats import median_abs_deviation

def is_outlier(adata, metric: str, nmads: int = 5):
    M = adata.obs[metric]
    median = np.median(M)
    mad = median_abs_deviation(M, scale='normal')
    # Filter outliers only on the upper end for genes/counts, but we might want both ends
    # Usually we want upper end for n_genes/n_counts to remove doublets, and lower end to remove empty droplets (already use min_genes=200 though)
    return (M < median - nmads * mad) | (M > median + nmads * mad)

def qc_and_save(adata, disease_prefix, accession_id, output_file, d_name,
                mt_max=20, skip_scrublet=False,
                min_genes=200, min_counts=None, max_genes=None, max_counts=None):
    print("  Applying Universal Annotations...")
    adata.obs['batch_id'] = d_name
    adata.obs['disease_state'] = disease_prefix
    adata.obs['accession_id'] = accession_id
    
    # Prefix barcodes safely
    if hasattr(adata, 'obs_names_make_unique'):
        adata.obs_names_make_unique()
        adata.var_names_make_unique()
    
    if not adata.obs_names[0].startswith(f"{accession_id}_"):
        adata.obs_names = [f"{accession_id}_{b}" for b in adata.obs_names]
        if hasattr(adata, 'obs_names_make_unique'):
            adata.obs_names_make_unique()

    print("  Executing Adaptive QC Checkpoint 1...")
    adata.var['mt'] = adata.var_names.str.upper().str.startswith('MT-')
    adata.var['ribo'] = adata.var_names.str.upper().str.startswith(("RPS", "RPL"))
    
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt', 'ribo'], percent_top=None, log1p=False, inplace=True)
    
    adata.obs['n_counts'] = adata.obs['total_counts']
    adata.obs['n_genes'] = adata.obs['n_genes_by_counts']
    
    print(f"    - Pre-QC Cell Count: {adata.n_obs}")

    # 1. Doublet Detection via Scrublet (skipped for datasets with biological doublets e.g. binucleated hepatocytes)
    if skip_scrublet:
        print(f"    - Scrublet intentionally skipped (biological doublets present or pre-filtered)")
    else:
        try:
            sc.pp.scrublet(adata, random_state=42)
            if 'predicted_doublet' in adata.obs:
                n_doublets = adata.obs['predicted_doublet'].sum()
                adata = adata[~adata.obs['predicted_doublet'], :].copy()
                print(f"    - Post-Scrublet Cell Count: {adata.n_obs} ({n_doublets} doublets removed)")
        except Exception as e:
            print(f"    - Scrublet skipped/failed: {e}")

    # 2. Hard lower-bound filtering (paper-extracted thresholds)
    if min_counts is not None:
        sc.pp.filter_cells(adata, min_counts=min_counts)
        print(f"    - min_counts filter applied: {min_counts}")
    sc.pp.filter_cells(adata, min_genes=min_genes)
    
    # Hard upper-bound filters (paper-extracted, applied before MAD to avoid inflating statistics)
    if max_genes is not None:
        n_before = adata.n_obs
        adata = adata[adata.obs['n_genes_by_counts'] <= max_genes, :].copy()
        print(f"    - max_genes={max_genes} filter: {n_before - adata.n_obs:,} cells removed")
    if max_counts is not None:
        n_before = adata.n_obs
        adata = adata[adata.obs['total_counts'] <= max_counts, :].copy()
        print(f"    - max_counts={max_counts} filter: {n_before - adata.n_obs:,} cells removed")

    if adata.n_obs > 10:  # Ensures we don't calculate stats on empty arrays
        adata.obs['outlier_counts'] = is_outlier(adata, 'total_counts', 5)
        adata.obs['outlier_genes'] = is_outlier(adata, 'n_genes_by_counts', 5)
        # EXPLANATION: mt_max is dataset-specific — hepatocyte-rich tissues need higher thresholds (e.g. 50%)
        # because healthy hepatocytes naturally have more mitochondria than immune cells
        adata.obs['mt_outlier'] = is_outlier(adata, 'pct_counts_mt', 5) | (adata.obs['pct_counts_mt'] > mt_max)
        print(f"    - MT% hard cap applied: {mt_max}%")
        
        adata = adata[(~adata.obs['outlier_counts']) & (~adata.obs['outlier_genes']) & (~adata.obs['mt_outlier']), :].copy()
    
    print(f"    - Post-Adaptive QC Cell Count: {adata.n_obs}")

    # CRITICAL FIX: Store raw counts layer for downstream scVI integration
    adata.layers["counts"] = adata.X.copy()
    print(f"  ✅ Stored raw counts in .layers['counts'] for scVI integration")
    
    print(f"  Exporting strictly standardized format to {output_file}")
    
    # Safe overwrite: remove if exists to prevent corruption writing
    if os.path.exists(output_file):
        os.remove(output_file)
        
    adata.write(output_file, compression='gzip')
    
    del adata
    gc.collect()
