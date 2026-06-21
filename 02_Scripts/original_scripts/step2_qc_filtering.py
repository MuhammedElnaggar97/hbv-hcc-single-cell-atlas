"""
Step 2 — QC violin plots + MAD filtering
Generates plots for review, saves filtered datasets
"""
import scanpy as sc
import pandas as pd
import numpy as np
import os, warnings, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')
np.random.seed(42)

_desk = "/Users/muhammedelnaggar/Desktop/Master's"
_edit = [f for f in os.listdir(_desk) if 'edit' in f.lower()][0]
BASE = os.path.join(_desk, _edit, "01_Datasets")
IN = os.path.join(os.path.dirname(BASE), "05_Outputs", "step1_loaded")
OUT = os.path.join(os.path.dirname(BASE), "05_Outputs", "step2_qc_plots")
os.makedirs(OUT, exist_ok=True)

datasets = [
    ("GSE124395", "Healthy (mCEL-Seq2)"),
    ("GSE129933", "Healthy (10x)"),
    ("GSE136103", "Healthy + Cirrhotic (10x)"),
    ("GSE112271", "HBV-HCC (10x)"),
    ("GSE140228", "HBV-HCC (10x Droplet)"),
    ("GSE149614", "HBV-HCC (10x)"),
    ("GSE151530", "HBV-HCC (10x)"),
    ("GSE156625", "HBV-HCC (10x)"),
    ("GSE282701", "HBV-HCC (SeekOne)"),
]

def mad_upper(data, n=3):
    med = np.median(data)
    mad = np.median(np.abs(data - med))
    return med + n * mad

def mad_lower(data, n=3):
    med = np.median(data)
    mad = np.median(np.abs(data - med))
    return med - n * mad

all_results = []

for name, desc in datasets:
    print(f"\n=== {name} ({desc}) ===")
    path = os.path.join(IN, f"{name}_loaded.h5ad")
    a = sc.read_h5ad(path)
    
    # Make names unique to avoid indexing issues
    if not a.var_names.is_unique:
        a.var_names_make_unique()
    if not a.obs_names.is_unique:
        a.obs_names_make_unique()
    
    # Calculate metrics if not present
    if 'n_genes_by_counts' not in a.obs.columns:
        sc.pp.calculate_qc_metrics(a, percent_top=None, log1p=False, inplace=True)
    
    # Calculate MT% and ribo% if not present
    if 'pct_counts_mt' not in a.obs.columns:
        mito_genes = [g for g in a.var_names if g.startswith('MT-') or g.startswith('mt-') or 'MT-' in g]
        if not mito_genes:
            # Try Ensembl-style names (ENSG with mitochondrial prefix)
            mito_genes = [g for g in a.var_names if 'MT' in g.upper() and ('ATP' in g.upper() or 'CO' in g.upper() or 'ND' in g.upper() or 'CYB' in g.upper())]
        if mito_genes:
            try:
                mito_counts = a[:, mito_genes].X
                if hasattr(mito_counts, 'toarray'):
                    mito_sum = np.array(mito_counts.sum(axis=1)).flatten()
                    total_sum = np.array(a.X.sum(axis=1)).flatten()
                else:
                    mito_sum = mito_counts.sum(axis=1)
                    total_sum = a.X.sum(axis=1)
                a.obs['pct_counts_mt'] = mito_sum / total_sum * 100
            except:
                a.obs['pct_counts_mt'] = 0
        else:
            a.obs['pct_counts_mt'] = 0
            print("  ⚠️ No MT genes found")
    
    if 'pct_counts_ribo' not in a.obs.columns:
        ribo_genes = [g for g in a.var_names if g.startswith(('RPS', 'RPL')) and '_' not in g]
        if not ribo_genes:
            # Try broader search
            ribo_genes = [g for g in a.var_names if g.startswith(('RPS', 'RPL', 'MRPS', 'MRPL'))][:50]
        if ribo_genes:
            try:
                # Subset first to avoid duplicate index issue
                a_sub = a[:, [g for g in ribo_genes if g in a.var_names]]
                ribo_counts = a_sub.X
                if hasattr(ribo_counts, 'toarray'):
                    ribo_sum = np.array(ribo_counts.sum(axis=1)).flatten()
                    total_sum = np.array(a.X.sum(axis=1)).flatten()
                else:
                    ribo_sum = ribo_counts.sum(axis=1)
                    total_sum = a.X.sum(axis=1)
                a.obs['pct_counts_ribo'] = ribo_sum / total_sum * 100
            except:
                a.obs['pct_counts_ribo'] = 0
        else:
            a.obs['pct_counts_ribo'] = 0
    
    # Apply MAD thresholds (floor at 0 for lower bounds)
    mt_upper = mad_upper(a.obs['pct_counts_mt'].values) if a.obs['pct_counts_mt'].max() > 0 else 100
    ng_lower = max(0, mad_lower(a.obs['n_genes_by_counts'].values))
    umi_lower = max(0, mad_lower(a.obs['total_counts'].values))
    
    # Also set a hard minimum: at least 200 genes (standard in field)
    ng_lower = max(ng_lower, 200)
    
    print(f"  Median MT%: {a.obs['pct_counts_mt'].median():.1f}%")
    print(f"  MAD MT upper: {mt_upper:.1f}%")
    print(f"  Median nGenes: {a.obs['n_genes_by_counts'].median():.0f}")
    print(f"  MAD nGenes lower (applied): {ng_lower:.0f}")
    print(f"  Median UMIs: {a.obs['total_counts'].median():.0f}")
    print(f"  MAD UMI lower (applied): {umi_lower:.0f}")
    
    # Create figure with 4 violin plots
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(f'{name} — {desc}', fontsize=14, fontweight='bold')
    
    # nGenes
    axes[0,0].violinplot(a.obs['n_genes_by_counts'].values, vert=False)
    axes[0,0].axvline(ng_lower, color='red', linestyle='--', label=f'MAD lower = {ng_lower:.0f}')
    axes[0,0].set_xlabel('Number of genes per cell')
    axes[0,0].set_title(f'nGenes (median: {a.obs["n_genes_by_counts"].median():.0f})')
    axes[0,0].legend(fontsize=8)
    
    # UMIs
    axes[0,1].violinplot(a.obs['total_counts'].values, vert=False)
    axes[0,1].axvline(umi_lower, color='red', linestyle='--', label=f'MAD lower = {umi_lower:.0f}')
    axes[0,1].set_xlabel('Total UMI counts per cell')
    axes[0,1].set_title(f'nUMI (median: {a.obs["total_counts"].median():.0f})')
    axes[0,1].legend(fontsize=8)
    
    # MT%
    axes[1,0].violinplot(a.obs['pct_counts_mt'].values, vert=False)
    axes[1,0].axvline(mt_upper, color='red', linestyle='--', label=f'MAD upper = {mt_upper:.1f}%')
    axes[1,0].set_xlabel('Mitochondrial %')
    axes[1,0].set_title(f'MT% (median: {a.obs["pct_counts_mt"].median():.1f}%)')
    axes[1,0].legend(fontsize=8)
    
    # ribo%
    if 'pct_counts_ribo' in a.obs.columns:
        axes[1,1].violinplot(a.obs['pct_counts_ribo'].values, vert=False)
        axes[1,1].set_xlabel('Ribosomal %')
        axes[1,1].set_title(f'Ribo% (median: {a.obs["pct_counts_ribo"].median():.1f}%)')
    else:
        axes[1,1].text(0.5, 0.5, 'No ribo genes found', ha='center')
        axes[1,1].set_title('Ribo% — N/A')
    
    plt.tight_layout()
    plot_path = os.path.join(OUT, f"{name}_violin.png")
    plt.savefig(plot_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Plot saved: {plot_path}")
    
    # Count cells that would pass
    mt_pass = a.obs['pct_counts_mt'] <= mt_upper
    ng_pass = a.obs['n_genes_by_counts'] >= ng_lower
    umi_pass = a.obs['total_counts'] >= umi_lower
    all_pass = mt_pass & ng_pass & umi_pass
    
    print(f"  Would keep: {all_pass.sum()}/{a.n_obs} cells ({all_pass.sum()/a.n_obs*100:.1f}%)")
    print(f"  Would drop: {(~all_pass).sum()} cells")
    
    all_results.append({
        'Dataset': name,
        'Before': a.n_obs,
        'After': all_pass.sum(),
        'Dropped': (~all_pass).sum(),
        'MT_cutoff': f'{mt_upper:.1f}%',
        'nGenes_cutoff': f'{ng_lower:.0f}',
        'UMI_cutoff': f'{umi_lower:.0f}',
    })
    
    # Save filtered version
    a_filtered = a[all_pass].copy()
    a_filtered.write(os.path.join(OUT.replace('step2_qc_plots', 'step1_loaded'), f"{name}_qc_passed.h5ad"))
    
    del a, a_filtered

# Summary table
print("\n\n" + "="*70)
print("QC FILTERING SUMMARY — ALL DATASETS")
print("="*70)
df = pd.DataFrame(all_results)
print(df.to_string(index=False))
print(f"\nTotal before: {df['Before'].sum():,}")
print(f"Total after: {df['After'].sum():,}")
print(f"Total dropped: {df['Dropped'].sum():,}")
print(f"Retention rate: {df['After'].sum()/df['Before'].sum()*100:.1f}%")
