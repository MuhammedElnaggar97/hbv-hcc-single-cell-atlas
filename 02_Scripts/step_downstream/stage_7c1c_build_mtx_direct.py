#!/usr/bin/env python
"""
Stage 7c (step 1c) — build CellChat MTX input DIRECTLY from the normalized files (robust, self-contained).
Supersedes 7c1+7c1b (the intermediate h5ad lost its X). Full loads + explicit float32 + .mtx output.
Outputs per condition: {Tumor,Normal}_matrix.mtx (genes x cells), _genes.txt, _barcodes.txt, _meta.csv
"""
import gc, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io, scanpy as sc, anndata as ad
from pathlib import Path

try: pd.set_option("future.infer_string", False)
except Exception: pass
rng = np.random.default_rng(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream/cellchat_input"; OUT.mkdir(parents=True, exist_ok=True)
CAP = 2000
CONFIG = {
    "GSE140228": {"tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}
LABEL = {
    "Hepatocyte":"Hepatocyte","Endothelial cell":"Endothelial","LSEC":"LSEC","Hepatic stellate/fibroblast":"Stellate",
    "Kupffer cell":"Kupffer","Macrophage (TAM)":"TAM","Monocyte":"Monocyte","Neutrophil":"Neutrophil",
    "cDC":"cDC","pDC":"pDC","Mast cell":"Mast","B cell":"B","Plasma cell":"Plasma",
    "CD8+ T (cytotoxic)":"CD8_cytotoxic","CD8+ T (effector-memory)":"CD8_EM","CD8+ exhausted T":"CD8_exhausted",
    "CD4+ T (naive/central)":"CD4_naive","CD4+ T (memory)":"CD4_memory","Regulatory T (Treg)":"Treg",
    "NK cell":"NK","Proliferating T/NK":"Prolif",
}

# pass 1: per-cell (dataset, label, tissue) from atlas + normalized obs (backed) -> downsample
atlas = ad.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v2.h5ad", backed="r")
meta = atlas.obs[["dataset","cell_type_fine"]].copy(); meta["name"] = atlas.obs_names
atlas.file.close()
meta = meta[meta["dataset"].astype(str).isin(CONFIG) & meta["cell_type_fine"].isin(LABEL)].copy()
meta["tissue_group"] = None
common = None
for ds in CONFIG:
    m = meta["dataset"].astype(str).values == ds
    cores = [n[len(ds)+1:] for n in meta["name"].values[m]]
    nb = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r")
    meta.loc[m, "tissue_group"] = nb.obs[CONFIG[ds]["tissue"]].astype(str).reindex(cores).map(CONFIG[ds]["map"]).values
    gset = set(map(str, nb.var_names)); common = gset if common is None else (common & gset)
    nb.file.close()
meta = meta.dropna(subset=["tissue_group"])
meta["cellchat_label"] = meta["cell_type_fine"].map(LABEL)
common = sorted(common)
print("common genes across 4 datasets:", len(common))

keep = []
for (tg, ct), g in meta.groupby(["tissue_group","cellchat_label"]):
    idx = g.index.values
    keep.extend(idx if len(idx) <= CAP else rng.choice(idx, CAP, replace=False))
meta = meta.loc[keep]
print("selected:", len(meta), meta.groupby("tissue_group").size().to_dict())

# pass 2: full load per dataset, coerce float, align genes, subset selected cells
parts = {"Tumor": [], "Normal": []}
for ds in CONFIG:
    norm = sc.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad")
    X = norm.X
    if X.dtype == object: X = X.astype("float32")
    norm.X = sp.csr_matrix(X)
    norm = norm[:, common].copy()                 # align/reorder to common genes
    for tg in ["Tumor","Normal"]:
        sds = meta[(meta["dataset"].astype(str) == ds) & (meta["tissue_group"] == tg)]
        if not len(sds): continue
        cores = [n[len(ds)+1:] for n in sds["name"].values]
        sub = norm[cores].copy()
        a = ad.AnnData(X=sp.csr_matrix(sub.X.astype("float32")),
                       obs=pd.DataFrame({"cellchat_label": sds["cellchat_label"].values}, index=sds["name"].values),
                       var=pd.DataFrame(index=common))
        parts[tg].append(a)
    print(f"  {ds} pulled"); del norm; gc.collect()

for tg in ["Tumor","Normal"]:
    comb = ad.concat(parts[tg], join="inner")
    Xt = sp.csr_matrix(comb.X.astype("float32")).T.tocsr()
    print(f"{tg}: genes x cells = {Xt.shape} | Xmax {float(Xt.max()):.2f} | groups {comb.obs['cellchat_label'].nunique()}")
    scipy.io.mmwrite(str(OUT / f"{tg}_matrix.mtx"), Xt, field="real")
    (OUT / f"{tg}_genes.txt").write_text("\n".join(map(str, comb.var_names)))
    (OUT / f"{tg}_barcodes.txt").write_text("\n".join(map(str, comb.obs_names)))
    comb.obs[["cellchat_label"]].to_csv(OUT / f"{tg}_meta.csv")
    del comb; gc.collect()
print("STAGE 7c MTX build DONE")
