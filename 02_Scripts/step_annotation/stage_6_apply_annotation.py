#!/usr/bin/env python
"""
Stage 6 (apply) — map Leiden 0.6 clusters -> final cell types and build the annotated atlas.

Cluster->cell-type mapping is the consolidation of the multi-agent annotation (per-cluster call +
adversarial verify) in 05_Outputs/annotation/per_cluster_calls.json, harmonized to concise
lineage-level labels. Stress/heat-shock clusters are folded into their underlying lineage.
Malignant-vs-normal hepatocyte and fine immune states (Treg, terminally-exhausted CD8) are NOT
split here — they need inferCNV / immune-compartment subclustering (flagged for Stage 6b / 7).

Outputs (05_Outputs/annotation/):
  atlas_annotated_v1.h5ad       integrated atlas + obs['cell_type'], obs['compartment']
  cluster_to_celltype.csv       per-cluster final label + size + %HBV
  celltype_roster.csv           per cell type: n_cells, n_clusters, %HBV
  celltype_by_etiology.csv      cell type x (HBV-HCC / Healthy) counts + % (Stage 7 preview)
  plots/umap_celltype.png, plots/umap_compartment.png, plots/dotplot_celltype_markers.png
"""
import numpy as np, pandas as pd, scanpy as sc
from pathlib import Path

sc.settings.verbosity = 1
np.random.seed(42)
try: pd.set_option("future.infer_string", False)
except Exception: pass
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
ATLAS = BASE / "05_Outputs/Kaggle_output/latent 50/atlas_integrated_scvi.h5ad"
OUT = BASE / "05_Outputs/annotation"; (OUT / "plots").mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(OUT / "plots")
RES = "leiden_r0.6"

CL2TYPE = {
    "0":"Hepatocyte","1":"Hepatocyte","2":"Hepatocyte","3":"Hepatocyte","4":"Hepatocyte",
    "5":"Hepatocyte","10":"Hepatocyte","20":"Hepatocyte","29":"Hepatocyte","32":"Hepatocyte",
    "6":"Endothelial cell","7":"LSEC",
    "21":"Hepatic stellate/fibroblast",
    "8":"Kupffer cell","9":"Macrophage (TAM)","26":"Macrophage (TAM)","27":"Monocyte",
    "31":"Neutrophil","23":"cDC","19":"pDC","30":"Mast cell",
    "18":"B cell","22":"Plasma cell",
    "14":"CD8+ T cell","13":"CD4+ T cell","16":"CD4+ T cell",
    "11":"T cell (resting/naive)","15":"T cell (resting/naive)","25":"T cell (resting/naive)",
    "12":"NK cell","24":"NK cell","28":"NK cell",
    "17":"Proliferating lymphocyte",
}
TYPE2COMP = {
    "Hepatocyte":"Parenchymal",
    "Endothelial cell":"Endothelial","LSEC":"Endothelial",
    "Hepatic stellate/fibroblast":"Mesenchymal",
    "Kupffer cell":"Myeloid","Macrophage (TAM)":"Myeloid","Monocyte":"Myeloid",
    "Neutrophil":"Myeloid","cDC":"Myeloid","pDC":"Myeloid","Mast cell":"Myeloid",
    "B cell":"B/Plasma","Plasma cell":"B/Plasma",
    "CD8+ T cell":"Lymphoid","CD4+ T cell":"Lymphoid","T cell (resting/naive)":"Lymphoid",
    "NK cell":"Lymphoid","Proliferating lymphocyte":"Lymphoid",
}

def sanitize(a):
    """Coerce indices + string/categorical cols to plain object so h5ad write works (ArrowString bug)."""
    a.obs.index = pd.Index(np.asarray(a.obs.index, dtype=object))
    a.var.index = pd.Index(np.asarray(a.var.index, dtype=object))
    for df in (a.obs, a.var):
        for c in list(df.columns):
            s = df[c]
            if isinstance(s.dtype, pd.CategoricalDtype):
                df[c] = pd.Categorical(np.asarray(s.astype(object), dtype=object))
            elif s.dtype == object or pd.api.types.is_string_dtype(s):
                df[c] = np.asarray(s.astype(object), dtype=object)
    return a

adata = sc.read_h5ad(ATLAS)
adata.obs["cell_type"] = adata.obs[RES].astype(str).map(CL2TYPE).astype("category")
adata.obs["compartment"] = adata.obs["cell_type"].astype(str).map(TYPE2COMP).astype("category")
assert adata.obs["cell_type"].isna().sum() == 0, "some clusters unmapped!"
print("annotated:", adata.shape, "|", adata.obs["cell_type"].nunique(), "cell types")

# per-cluster table
tbl = (adata.obs.groupby(RES, observed=True)
       .agg(cell_type=("cell_type","first"), compartment=("compartment","first"),
            n_cells=("cell_type","size"), pct_HBV=("Etiology", lambda s: round(100*(s=="HBV-HCC").mean(),1)))
       .sort_values("n_cells", ascending=False))
tbl.to_csv(OUT / "cluster_to_celltype.csv")

# roster
roster = (adata.obs.groupby("cell_type", observed=True)
          .agg(n_cells=("cell_type","size"), n_clusters=(RES, lambda s: s.nunique()),
               pct_HBV=("Etiology", lambda s: round(100*(s=="HBV-HCC").mean(),1)))
          .sort_values("n_cells", ascending=False))
roster.to_csv(OUT / "celltype_roster.csv")
print("\n=== CELL TYPE ROSTER ===\n", roster.to_string())

# composition: cell type x etiology (Stage 7 preview, descriptive only)
counts = pd.crosstab(adata.obs["cell_type"], adata.obs["Etiology"])
pct = (pd.crosstab(adata.obs["cell_type"], adata.obs["Etiology"], normalize="columns")*100).round(2)
comp = counts.join(pct, rsuffix="_pct_within_etiology")
comp.to_csv(OUT / "celltype_by_etiology.csv")
print("\n=== % of each etiology made up by each cell type ===\n", pct.to_string())

# plots
sc.pl.umap(adata, color="cell_type", show=False, save="_celltype.png")
sc.pl.umap(adata, color="compartment", show=False, save="_compartment.png")
present = set(adata.var_names)
DOT = {
    "Hepatocyte":["ALB","APOA1","TTR"], "LSEC":["CLEC4G","FCN2","OIT3"],
    "Endothelial cell":["PECAM1","VWF","RAMP2"], "Hepatic stellate/fibroblast":["ACTA2","COL1A1","TAGLN"],
    "Kupffer cell":["CD5L","MARCO","VSIG4"], "Macrophage (TAM)":["CD68","C1QA","CD163"],
    "Monocyte":["S100A8","S100A9","FCN1"], "Neutrophil":["CSF3R","FPR1","AQP9"],
    "cDC":["CLEC9A","CD1C","HLA-DPB1"], "pDC":["LILRA4","IRF7","PLD4"],
    "Mast cell":["TPSAB1","CPA3","MS4A2"], "B cell":["MS4A1","CD79A","BANK1"],
    "Plasma cell":["MZB1","DERL3","XBP1"], "CD8+ T cell":["CD8A","GZMK","CD3D"],
    "CD4+ T cell":["IL7R","CD3D","CD2"], "NK cell":["NKG7","GNLY","KLRF1"],
    "Proliferating lymphocyte":["MKI67","STMN1","TOP2A"],
}
DOT = {k:[g for g in v if g in present] for k,v in DOT.items()}; DOT = {k:v for k,v in DOT.items() if v}
sc.pl.dotplot(adata, DOT, groupby="cell_type", show=False, save="celltype_markers.png", standard_scale="var")

# save annotated atlas
sanitize(adata)
adata.write_h5ad(OUT / "atlas_annotated_v1.h5ad")
print("\nWROTE", OUT / "atlas_annotated_v1.h5ad", adata.shape)
print("STAGE 6 apply DONE")
