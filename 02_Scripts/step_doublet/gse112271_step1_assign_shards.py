"""
Step 1: Load clean QC-passed GSE112271, match each cell barcode to its 10x shard,
save a clean intermediate h5ad with `shard_recovered` column.

This is run in Python because the R zellkonverter writer corrupts categorical columns.
"""
import pandas as pd
# CRITICAL: disable pandas 3.x Arrow-string default so anndata writer works
pd.set_option('future.infer_string', False)
try:
    pd.set_option('mode.string_storage', 'python')
except Exception:
    pass

import anndata as ad
import numpy as np
import gzip
from pathlib import Path

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
SRC  = BASE / "05_Outputs/qc_passed/GSE112271_metadata_fixed.h5ad"
RAW  = BASE / "01_Datasets/SC-HCC-GSE112271"
OUT_DIR = BASE / "05_Outputs/doublet_labeled"
OUT_DIR.mkdir(exist_ok=True)
INTERMEDIATE = OUT_DIR / "GSE112271_with_shards.h5ad"

shard_files = {
    "Pt13.a": RAW / "GSM3064818_Pt13.a_barcodes.tsv.gz",
    "Pt13.b": RAW / "GSM3064819_Pt13.b_barcodes.tsv.gz",
    "Pt13.c": RAW / "GSM3064820_Pt13.c_barcodes.tsv.gz",
    "Pt14.a": RAW / "GSM3064821_Pt14.a_barcodes.tsv.gz",
    "Pt14.b": RAW / "GSM3064822_Pt14.b_barcodes.tsv.gz",
    "Pt14.c": RAW / "GSM3064823_Pt14.c_barcodes.tsv.gz",
    "Pt14.d": RAW / "GSM3064824_Pt14.d_barcodes.tsv.gz",
}

print("Loading clean QC-passed GSE112271...")
a = ad.read_h5ad(SRC)
print(f"Shape: {a.shape}")
print(f"obs cols: {list(a.obs.columns)}")

# Make obs_names unique (R writer issue means we may have dupes)
a.obs_names_make_unique()
h5_barcodes = a.obs_names.tolist()
h5_cores = [bc.split('-')[0] for bc in h5_barcodes]

print("\nReading raw shard barcodes:")
shard_sets = {}
for sh, p in shard_files.items():
    with gzip.open(p, 'rt') as fh:
        bcs = [line.strip() for line in fh]
    bcs = [b.rstrip('-1').rstrip('-') for b in bcs] if any('-1' in b for b in bcs[:5]) else bcs
    # Use 16bp core
    bcs = [b.split('-')[0] for b in bcs]
    shard_sets[sh] = set(bcs)
    print(f"  {sh}: {len(bcs)} barcodes ({len(shard_sets[sh])} unique)")

print("\nMatching cells to shards...")
shard_assignment = []
n_hits_dist = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 0, 7: 0}
for core in h5_cores:
    hits = [sh for sh, s in shard_sets.items() if core in s]
    if len(hits) == 1:
        shard_assignment.append(hits[0])
    elif len(hits) > 1:
        shard_assignment.append("ambiguous")
    else:
        shard_assignment.append("unmapped")
    n_hits_dist[len(hits)] += 1

a.obs["shard_recovered"] = pd.Categorical(shard_assignment)

print(f"\nMatch distribution by number of shards hit:")
for k, v in n_hits_dist.items():
    if v > 0:
        print(f"  {k} shards: {v} cells")

print(f"\nShard assignment counts:")
print(a.obs["shard_recovered"].value_counts())

n_unmapped = (a.obs["shard_recovered"] == "unmapped").sum()
if n_unmapped / a.n_obs > 0.01:
    raise SystemExit(f"ABORT: {n_unmapped} cells ({n_unmapped/a.n_obs*100:.2f}%) unmapped — too many.")

# Add patient column for convenience
patient = []
for s in shard_assignment:
    if s.startswith("Pt13"): patient.append("Pt13")
    elif s.startswith("Pt14"): patient.append("Pt14")
    else: patient.append(s)
a.obs["patient_recovered"] = pd.Categorical(patient)
print(f"\nPatient recovered:")
print(a.obs["patient_recovered"].value_counts())

# Convert all string-like columns (incl. categorical) to numpy object dtype
# anndata's h5ad writer can't handle pandas 3.x Arrow string arrays
import pandas as pd
def fix_df(df):
    df.index = pd.Index([str(x) for x in df.index], dtype=object)
    new = {}
    for col in df.columns:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            # rebuild categorical with object-dtype categories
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
a.obs = fix_df(a.obs)
a.var = fix_df(a.var)

# Save intermediate
print(f"\nSaving intermediate h5ad to {INTERMEDIATE}...")
a.write_h5ad(INTERMEDIATE)
print("Done.")
