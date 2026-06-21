"""
Filter doublets from all 10 labeled datasets.

Rule: drop cells where doublet_class == "doublet".
Keep: singlet, ambiguous, skipped_too_small, not_applicable_smartseq2.

Outputs:
  - 05_Outputs/doublet_filtered/*.h5ad — 10 cleaned files
  - 05_Outputs/doublet_filtered/filtering_log.csv — before/after counts
"""
import pandas as pd
pd.set_option('future.infer_string', False)
try: pd.set_option('mode.string_storage', 'python')
except Exception: pass

import anndata as ad
import numpy as np
from pathlib import Path
import shutil

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
IN_DIR  = BASE / "05_Outputs/doublet_labeled"
OUT_DIR = BASE / "05_Outputs/doublet_filtered"
OUT_DIR.mkdir(exist_ok=True)

files = [
    "GSE112271_metadata_fixed.h5ad",
    "GSE124395_metadata_fixed.h5ad",
    "GSE129933_metadata_fixed.h5ad",
    "GSE136103_metadata_fixed.h5ad",
    "GSE140228_metadata_fixed.h5ad",
    "GSE149614_metadata_fixed.h5ad",
    "GSE151530_metadata_fixed.h5ad",
    "GSE156625_metadata_fixed.h5ad",
    "GSE282701_metadata_fixed.h5ad",
    "GSE282701_nonB_HCC.h5ad",
]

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

log_rows = []

for fname in files:
    dataset = fname.replace("_metadata_fixed.h5ad", "").replace(".h5ad", "")
    print(f"\n=== {dataset} ===")
    in_path  = IN_DIR / fname
    out_path = OUT_DIR / fname

    a = ad.read_h5ad(in_path)
    n_before = a.n_obs

    classes = a.obs["doublet_class"].astype(object)
    n_singlet  = int((classes == "singlet").sum())
    n_doublet  = int((classes == "doublet").sum())
    n_ambig    = int((classes == "ambiguous").sum())
    n_skipped  = int((classes == "skipped_too_small").sum())
    n_na_smart = int((classes == "not_applicable_smartseq2").sum())
    n_other    = n_before - (n_singlet + n_doublet + n_ambig + n_skipped + n_na_smart)

    print(f"  Before: {n_before} cells")
    print(f"    singlet={n_singlet}, doublet={n_doublet}, ambiguous={n_ambig}, "
          f"skipped_too_small={n_skipped}, not_applicable_smartseq2={n_na_smart}, other={n_other}")

    # Keep everything except "doublet"
    keep_mask = (classes != "doublet").values
    a_filt = a[keep_mask, :].copy()
    n_after = a_filt.n_obs
    n_dropped = n_before - n_after
    pct_dropped = round(n_dropped/n_before*100, 2)

    print(f"  After:  {n_after} cells (dropped {n_dropped}, {pct_dropped}%)")

    # Sanity check
    assert n_dropped == n_doublet, f"Mismatch: dropped {n_dropped} but doublet count was {n_doublet}"

    # Clean strings and write
    a_filt.obs = fix_df(a_filt.obs)
    a_filt.var = fix_df(a_filt.var)
    a_filt.write_h5ad(out_path)
    print(f"  Saved: {out_path.name}")

    log_rows.append({
        "dataset": dataset,
        "n_before": n_before,
        "n_singlet": n_singlet,
        "n_doublet_dropped": n_doublet,
        "n_ambiguous_kept": n_ambig,
        "n_skipped_too_small_kept": n_skipped,
        "n_not_applicable_smartseq2_kept": n_na_smart,
        "n_after": n_after,
        "pct_dropped": pct_dropped,
    })

# Save filtering log
log_df = pd.DataFrame(log_rows)
total_row = {
    "dataset": "TOTAL",
    "n_before": log_df["n_before"].sum(),
    "n_singlet": log_df["n_singlet"].sum(),
    "n_doublet_dropped": log_df["n_doublet_dropped"].sum(),
    "n_ambiguous_kept": log_df["n_ambiguous_kept"].sum(),
    "n_skipped_too_small_kept": log_df["n_skipped_too_small_kept"].sum(),
    "n_not_applicable_smartseq2_kept": log_df["n_not_applicable_smartseq2_kept"].sum(),
    "n_after": log_df["n_after"].sum(),
    "pct_dropped": round(log_df["n_doublet_dropped"].sum() / log_df["n_before"].sum() * 100, 2),
}
log_df = pd.concat([log_df, pd.DataFrame([total_row])], ignore_index=True)

log_path = OUT_DIR / "filtering_log.csv"
log_df.to_csv(log_path, index=False)
print(f"\nFiltering log saved: {log_path}")
print("\n========== SUMMARY ==========")
print(log_df.to_string(index=False))
