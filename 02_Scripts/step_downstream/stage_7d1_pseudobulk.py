#!/usr/bin/env python
"""
Stage 7d (step 1) — build pseudobulk count matrix: summed raw counts per (patient x tissue),
for the paired HBV patients (tumor + adjacent-normal). Input to edgeR paired DEG (7d2).
Outputs: 05_Outputs/downstream/deg/pseudobulk_counts.csv (genes x samples), pseudobulk_samples.csv
"""
import gc, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
from pathlib import Path
try: pd.set_option("future.infer_string", False)
except Exception: pass
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream/deg"; OUT.mkdir(parents=True, exist_ok=True)
MINCELLS = 20
CONFIG = {
    "GSE140228": {"patient": "Donor",     "tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"patient": "patient",   "tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"patient": "patientno", "tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"patient": "patient_id","tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}
# common genes across the 4 datasets
common = None
for ds in CONFIG:
    v = set(map(str, ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r").var_names))
    common = v if common is None else (common & v)
common = sorted(common)
print("common genes:", len(common))

samples = {}  # (puid, tissue) -> summed counts vector (len common)
sizes = {}
for ds in CONFIG:
    norm = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad")
    C = norm.layers["counts"]
    if C.dtype == object: C = C.astype("float32")
    C = sp.csr_matrix(C)
    gpos = pd.Index(norm.var_names).get_indexer(common)
    C = C[:, gpos]                                            # cells x common
    pat = norm.obs[CONFIG[ds]["patient"]].astype(str).values
    tis = pd.Series(norm.obs[CONFIG[ds]["tissue"]].astype(str).values).map(CONFIG[ds]["map"]).values
    df = pd.DataFrame({"pat": pat, "tis": tis}); df["row"] = np.arange(len(df))
    for (p, t), g in df[df["tis"].isin(["Tumor", "Normal"])].groupby(["pat", "tis"]):
        key = (f"{ds}|{p}", t)
        v = np.asarray(C[g["row"].values].sum(axis=0)).ravel()
        samples[key] = v; sizes[key] = len(g)
    print(f"  {ds} aggregated"); del norm, C; gc.collect()

# keep only patients with BOTH tissues >= MINCELLS (paired)
pats = {}
for (puid, t), n in sizes.items():
    pats.setdefault(puid, {})[t] = n
paired = [p for p, d in pats.items() if d.get("Tumor", 0) >= MINCELLS and d.get("Normal", 0) >= MINCELLS]
print("paired patients:", len(paired))

cols, sample_rows = [], []
mat = []
for puid in paired:
    for t in ["Tumor", "Normal"]:
        key = (puid, t); name = f"{puid}|{t}".replace(" ", "_")
        cols.append(name); mat.append(samples[key])
        sample_rows.append({"sample": name, "patient": puid, "tissue": t, "n_cells": sizes[key]})
counts = pd.DataFrame(np.array(mat).T, index=common, columns=cols).round().astype(int)
counts.to_csv(OUT / "pseudobulk_counts.csv")
pd.DataFrame(sample_rows).to_csv(OUT / "pseudobulk_samples.csv", index=False)
print("wrote pseudobulk_counts.csv", counts.shape, "| samples:", len(cols))
print("STAGE 7d-1 DONE")
