#!/usr/bin/env python
"""
Stage 7c (step 1) — build CellChat input: full-gene Tumor and Normal matrices with cell-type labels.

CellChat needs the whole ligand-receptor gene space, so we rebuild full-gene log-norm expression for the
paired HBV cells (4 datasets) from the normalized files, attach cell_type_fine + tissue, inner-join genes
across datasets, downsample per (tissue x cell type) to <=2000 cells for tractability, and write two h5ads
that R/CellChat reads (R only READS h5ad here — writes go through Python, per CLAUDE.md).

Outputs: 05_Outputs/downstream/cellchat_input/{Tumor,Normal}.h5ad  (X = log-norm, obs['cellchat_label'])
"""
import gc, numpy as np, pandas as pd, anndata as ad
from pathlib import Path

try: pd.set_option("future.infer_string", False)  # prevent ArrowStringArray (anndata can't write it) — CLAUDE.md
except Exception: pass
rng = np.random.default_rng(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream/cellchat_input"; OUT.mkdir(parents=True, exist_ok=True)
CAP = 2000
CONFIG = {
    "GSE140228": {"patient": "Donor",     "tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"patient": "patient",   "tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"patient": "patientno", "tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"patient": "patient_id","tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}
LABEL = {
    "Hepatocyte":"Hepatocyte","Endothelial cell":"Endothelial","LSEC":"LSEC","Hepatic stellate/fibroblast":"Stellate",
    "Kupffer cell":"Kupffer","Macrophage (TAM)":"TAM","Monocyte":"Monocyte","Neutrophil":"Neutrophil",
    "cDC":"cDC","pDC":"pDC","Mast cell":"Mast","B cell":"B","Plasma cell":"Plasma",
    "CD8+ T (cytotoxic)":"CD8_cytotoxic","CD8+ T (effector-memory)":"CD8_EM","CD8+ exhausted T":"CD8_exhausted",
    "CD4+ T (naive/central)":"CD4_naive","CD4+ T (memory)":"CD4_memory","Regulatory T (Treg)":"Treg",
    "NK cell":"NK","Proliferating T/NK":"Prolif",  # 'Unresolved (CD3-low)' dropped
}

# 1. atlas labels + tissue per cell (paired datasets, Tumor/Normal)
atlas = ad.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v2.h5ad", backed="r")
meta = atlas.obs[["dataset", "cell_type_fine"]].copy(); meta["name"] = atlas.obs_names
atlas.file.close()
meta = meta[meta["dataset"].astype(str).isin(CONFIG) & meta["cell_type_fine"].isin(LABEL)].copy()
meta["tissue_group"] = None
for ds in CONFIG:
    m = meta["dataset"].astype(str).values == ds
    cores = [n[len(ds)+1:] for n in meta["name"].values[m]]
    o = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r").obs
    meta.loc[m, "tissue_group"] = o[CONFIG[ds]["tissue"]].astype(str).reindex(cores).map(CONFIG[ds]["map"]).values
meta = meta.dropna(subset=["tissue_group"])
meta["cellchat_label"] = meta["cell_type_fine"].map(LABEL)

# 2. downsample per (tissue x cell type) to CAP
keep = []
for (tg, ct), g in meta.groupby(["tissue_group", "cellchat_label"]):
    idx = g.index.values
    keep.extend(idx if len(idx) <= CAP else rng.choice(idx, CAP, replace=False))
meta = meta.loc[keep]
print("after downsample:", meta.shape[0], "cells |", meta.groupby("tissue_group").size().to_dict())

# 3. pull full-gene log-norm for selected cells (backed row-subset = memory-light), per dataset
def sanitize(a):
    a.obs.index = pd.Index([str(x) for x in a.obs.index], dtype=object)
    a.var.index = pd.Index([str(x) for x in a.var.index], dtype=object)
    for c in list(a.obs.columns):
        s = a.obs[c]
        if s.dtype == object or pd.api.types.is_string_dtype(s) or isinstance(s.dtype, pd.CategoricalDtype):
            a.obs[c] = np.asarray(s.astype(str), dtype=object)
    return a

for tg in ["Tumor", "Normal"]:
    parts = []
    sub = meta[meta["tissue_group"] == tg]
    for ds in CONFIG:
        sds = sub[sub["dataset"].astype(str) == ds]
        if not len(sds): continue
        cores = [n[len(ds)+1:] for n in sds["name"].values]
        norm = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r")
        a = norm[cores].to_memory()
        a.obs_names = sds["name"].values
        a.obs["cellchat_label"] = sds["cellchat_label"].values
        a.X = a.X  # log-norm already in X
        parts.append(ad.AnnData(X=a.X, obs=a.obs[["cellchat_label"]].copy(), var=pd.DataFrame(index=a.var_names)))
        norm.file.close(); del norm, a; gc.collect()
    comb = ad.concat(parts, join="inner")
    sanitize(comb)
    comb.write_h5ad(OUT / f"{tg}.h5ad")
    print(f"{tg}: {comb.shape} | groups: {comb.obs['cellchat_label'].value_counts().to_dict()}")
    del comb, parts; gc.collect()
print("STAGE 7c-1 (build) DONE")
