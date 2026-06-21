#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
CellTypist concordance check for the manual 18-type annotation (independent, literature-standard).

Why: the manual annotation was marker-based + verification (Clarke et al. 2021 workflow). Running a
published automated annotator (CellTypist; Dominguez Conde et al. 2022) and showing agreement turns it
into a reproducible, citable cross-check (Abdelaal et al. 2019).

Input: pre-integration log-normalized matrix (14,685 genes — full enough for CellTypist, unlike the
3,000-HVG atlas) + the manual `cell_type` labels from the annotated atlas (same 239,810 cells).
Model: Immune_All_Low (cross-tissue immune; the liver epithelial/stromal lineages are out of its scope
and validated by markers instead). READ-ONLY on the atlases; writes only to extra_validation/celltypist/.
"""
import os, numpy as np, scanpy as sc, pandas as pd
np.random.seed(42)

PRE = "05_Outputs/pre_integration/atlas_primary_8_concat_hvg_pca.h5ad"   # log-norm, 14,685 genes
ANN = "05_Outputs/annotation/atlas_annotated_v2.h5ad"                    # manual cell_type labels
OUT = "05_Outputs/Kaggle_output/latent 50/extra_validation/celltypist"
os.makedirs(OUT, exist_ok=True)

import celltypist
print("loading inputs (read-only)...", flush=True)
adata = sc.read_h5ad(PRE)
ann   = sc.read_h5ad(ANN)
ann   = ann[adata.obs_names].copy()      # align order (barcodes verified identical)
assert (ann.obs_names == adata.obs_names).all(), "barcode alignment failed"
for c in ["cell_type", "cell_type_fine", "lineage_proxy", "leiden_r0.6"]:
    adata.obs[c] = ann.obs[c].values
del ann

print("running CellTypist (Immune_All_Low, majority-voted over leiden_r0.6)...", flush=True)
pred = celltypist.annotate(adata, model="Immune_All_Low.pkl",
                           majority_voting=True, over_clustering="leiden_r0.6")
pl = pred.predicted_labels
adata.obs["ct_pred"] = pl["predicted_labels"].values
adata.obs["ct_maj"]  = pl["majority_voting"].values if "majority_voting" in pl.columns else pl["predicted_labels"].values

# --- coarse immune-lineage agreement ---
def coarse_ct(lbl):
    l = str(lbl).lower()
    if "nk" in l: return "NK"
    if "plasma" in l: return "Plasma"
    if "b cell" in l or "b-cell" in l or "germinal" in l or "memory b" in l or "naive b" in l: return "B"
    if any(k in l for k in ["t cell","cd4","cd8","treg","tcm","tem","mait","helper","cytotoxic","tfh","th1","th2","th17","temra"]): return "T"
    if any(k in l for k in ["macrophage","monocyte","kupffer","mono","myeloid","mph"]): return "Myeloid"
    if any(k in l for k in ["dc","dendritic","plasmacytoid"]): return "DC"
    if "mast" in l: return "Mast"
    if any(k in l for k in ["neutrophil","granulocyte"]): return "Neutrophil"
    return "Other"

man_map = {"CD8+ T cell":"T","CD4+ T cell":"T","T cell (resting/naive)":"T","Proliferating lymphocyte":"T",
           "NK cell":"NK","B cell":"B","Plasma cell":"Plasma","Kupffer cell":"Myeloid",
           "Macrophage (TAM)":"Myeloid","Monocyte":"Myeloid","cDC":"DC","pDC":"DC",
           "Mast cell":"Mast","Neutrophil":"Neutrophil"}

imm = adata.obs["lineage_proxy"].isin(["T_NK","Myeloid","B_Plasma"]).values
d = adata.obs.loc[imm, ["cell_type","cell_type_fine","ct_pred","ct_maj"]].copy()
d["man_coarse"] = d["cell_type"].map(man_map).fillna("Other")
d["ct_coarse"]  = d["ct_maj"].map(coarse_ct)
agree = float((d["man_coarse"] == d["ct_coarse"]).mean())

pd.crosstab(d["cell_type"], d["ct_maj"]).to_csv(f"{OUT}/crosstab_celltype_vs_celltypist.csv")
pd.crosstab(d["man_coarse"], d["ct_coarse"]).to_csv(f"{OUT}/coarse_lineage_agreement.csv")
d.to_csv(f"{OUT}/percell_immune.csv")
with open(f"{OUT}/SUMMARY.txt","w") as f:
    f.write(f"CellTypist (Immune_All_Low) concordance vs manual annotation\n")
    f.write(f"immune cells compared: {int(imm.sum())}\n")
    f.write(f"coarse immune-lineage agreement: {agree:.3f}\n\n")
    f.write("per manual type -> top-3 CellTypist majority calls:\n")
    for ctp in d["cell_type"].cat.categories if hasattr(d["cell_type"],'cat') else sorted(d["cell_type"].unique()):
        sub = d.loc[d["cell_type"]==ctp, "ct_maj"].value_counts(normalize=True).head(3)
        f.write(f"  {ctp}: " + "; ".join(f"{k} {v*100:.0f}%" for k,v in sub.items()) + "\n")
print(f"IMMUNE coarse-lineage agreement: {agree:.3f} on {int(imm.sum())} cells", flush=True)
print("wrote ->", OUT, flush=True)
