#!/usr/bin/env python
"""
Stage 6 (compute) — per-cluster marker genes + canonical-lineage scores.

The integrated atlas already carries Leiden clusterings (0.4/0.6/0.8), the scVI latent, and UMAP.
This step does the deterministic prep for annotation:
  1. rank_genes_groups (Wilcoxon) on Leiden 0.6 -> top markers per cluster
  2. score each cluster against a curated liver-cell-type marker panel (score_genes) -> cluster x lineage table
  3. plots for human review (UMAP by cluster, dotplot of canonical markers)

Outputs (05_Outputs/annotation/):
  top_markers_leiden_r0.6.csv         cluster -> top 25 marker genes (+ scores)
  cluster_lineage_scores.csv          cluster x lineage mean signature score (the annotation aid)
  cluster_sizes.csv                   cells per cluster (+ dataset/etiology composition)
  plots/umap_leiden_r0.6.png, plots/dotplot_canonical.png, plots/umap_lineage_proxy.png
"""
import numpy as np, pandas as pd, scanpy as sc
from pathlib import Path

sc.settings.verbosity = 1
np.random.seed(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
ATLAS = BASE / "05_Outputs/Kaggle_output/latent 50/atlas_integrated_scvi.h5ad"
OUT = BASE / "05_Outputs/annotation"; (OUT / "plots").mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(OUT / "plots")
RES = "leiden_r0.6"

# Curated liver scRNA-seq marker panel (lineage -> markers). Standard references.
PANEL = {
    "Hepatocyte":       ["ALB","APOA1","APOA2","APOB","TTR","TF","CYP3A4","CYP2E1","HP","FGB","FGA","ASGR1","SERPINA1"],
    "Cholangiocyte":    ["KRT19","KRT7","EPCAM","SOX9","CFTR","ANXA4","FXYD2"],
    "Endothelial":      ["PECAM1","VWF","CD34","CLEC4G","CLEC4M","STAB2","FCN2","ENG","FLT1","KDR","RAMP2"],
    "Stellate_Fibro":   ["ACTA2","COL1A1","COL1A2","COL3A1","DCN","PDGFRB","RGS5","TAGLN"],
    "T_cell":           ["CD3D","CD3E","CD3G","CD2","TRAC","IL7R","CD8A","CD8B","CD4"],
    "NK_cell":          ["NKG7","GNLY","KLRD1","NCAM1","KLRF1","PRF1","KLRB1"],
    "Treg":             ["FOXP3","IL2RA","CTLA4","IKZF2"],
    "Exhausted_CD8":    ["PDCD1","LAG3","HAVCR2","TOX","TIGIT","GZMK","ENTPD1"],
    "B_cell":           ["MS4A1","CD79A","CD79B","CD19","BANK1"],
    "Plasma":           ["MZB1","IGHG1","JCHAIN","XBP1","CD38","DERL3"],
    "Myeloid_Macro":    ["CD68","CD14","LYZ","CD163","C1QA","C1QB","C1QC","AIF1","ITGAM"],
    "Kupffer":          ["MARCO","VSIG4","CD5L","TIMD4","SLC40A1"],
    "Monocyte":         ["FCN1","S100A8","S100A9","VCAN"],
    "cDC":              ["CLEC9A","CLEC10A","CD1C","FCER1A","BATF3","XCR1"],
    "pDC":              ["LILRA4","IL3RA","TCF4","IRF7","CLEC4C"],
    "Mast":             ["TPSAB1","TPSB2","CPA3","MS4A2","KIT"],
    "Proliferating":    ["MKI67","TOP2A","PCNA","STMN1","CENPF"],
    "Erythroid":        ["HBA1","HBA2","HBB","ALAS2"],
}

adata = sc.read_h5ad(ATLAS)
print("atlas:", adata.shape, "| X max:", float(adata.X.max()))
# ensure .X is log-normalized (not raw counts) for marker work
if float(adata.X.max()) > 20:
    print("X looks like counts -> rebuilding log1p from counts")
    adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
adata.obs[RES] = adata.obs[RES].astype("category")
present = {g for g in adata.var_names}
n_panel = sum(len(v) for v in PANEL.values())
n_have = sum(len([g for g in v if g in present]) for v in PANEL.values())
print(f"panel markers present in HVGs: {n_have}/{n_panel}")

# 1. rank_genes_groups -> top markers per cluster
sc.tl.rank_genes_groups(adata, RES, method="wilcoxon", n_genes=25, use_raw=False)
rg = adata.uns["rank_genes_groups"]
rows = []
for cl in rg["names"].dtype.names:
    for rank in range(len(rg["names"][cl])):
        rows.append({"cluster": cl, "rank": rank + 1,
                     "gene": rg["names"][cl][rank],
                     "logfoldchange": float(rg["logfoldchanges"][cl][rank]),
                     "pval_adj": float(rg["pvals_adj"][cl][rank])})
mk = pd.DataFrame(rows)
mk.to_csv(OUT / "top_markers_leiden_r0.6.csv", index=False)
print("wrote top_markers_leiden_r0.6.csv")

# 2. per-lineage signature scores -> cluster x lineage table
for lin, genes in PANEL.items():
    g = [x for x in genes if x in present]
    sc.tl.score_genes(adata, g, score_name=f"sig_{lin}", use_raw=False)
sig_cols = [f"sig_{l}" for l in PANEL]
lineage_tbl = adata.obs.groupby(RES, observed=True)[sig_cols].mean().round(3)
lineage_tbl.columns = [c.replace("sig_", "") for c in lineage_tbl.columns]
lineage_tbl["top_lineage"] = lineage_tbl.idxmax(axis=1)
lineage_tbl.to_csv(OUT / "cluster_lineage_scores.csv")
print("wrote cluster_lineage_scores.csv")

# 3. cluster sizes + composition
comp = adata.obs.groupby(RES, observed=True).agg(
    n_cells=("Etiology", "size"),
    pct_HBV=("Etiology", lambda s: round(100 * (s == "HBV-HCC").mean(), 1)),
    top_dataset=("dataset", lambda s: s.astype(str).value_counts().idxmax()),
    proxy=("lineage_proxy", lambda s: s.astype(str).value_counts().idxmax()),
)
comp.to_csv(OUT / "cluster_sizes.csv")
print("wrote cluster_sizes.csv")

# 4. plots for human review
sc.pl.umap(adata, color=RES, legend_loc="on data", show=False, save="_leiden_r0.6.png")
sc.pl.umap(adata, color="lineage_proxy", show=False, save="_lineage_proxy.png")
dot_markers = {l: [g for g in v if g in present][:4] for l, v in PANEL.items()}
sc.pl.dotplot(adata, dot_markers, groupby=RES, show=False, save="canonical.png", standard_scale="var")
print("STAGE 6 markers DONE")
