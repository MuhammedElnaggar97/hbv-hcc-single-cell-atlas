#!/usr/bin/env python
"""
Stage 6 QC — objective, reproducible validation of the annotation. No AI judgment:
every check is a number computed from the data, so it can be re-run and defended.

Checks (project 3-check standard + marker specificity):
  1. Retention/counts: all cells mapped, per-type sizes sane.
  2. Metadata integrity: no NaN in cell_type/compartment, one cell type per cluster.
  3. Biological specificity: each cell type's canonical markers are MOST enriched in that type
     (cell_type x marker mean-expression matrix + a per-type "defining marker is top" test).
  4. Fine-immune marker availability: are FOXP3/PDCD1/LAG3/TOX/CD4/CD8 present in the atlas
     (i.e. CAN Stage 6b resolve Tregs / exhausted CD8 on these genes?).

Outputs (05_Outputs/annotation/):
  qc_celltype_marker_means.csv     cell_type x marker mean log-expression
  qc_verdict.txt                   pass/flag summary
  plots/qc_marker_heatmap.png      the defensible annotation figure (read it yourself)
"""
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from pathlib import Path

np.random.seed(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
OUT = BASE / "05_Outputs/annotation"
sc.settings.figdir = str(OUT / "plots")
adata = sc.read_h5ad(OUT / "atlas_annotated_v1.h5ad")
present = set(adata.var_names)

# defining markers per cell type (used for the specificity "diagonal" test)
DEFINING = {
    "Hepatocyte":["ALB","APOA1"], "LSEC":["CLEC4G","FCN2"], "Endothelial cell":["RAMP2","PECAM1"],
    "Hepatic stellate/fibroblast":["COL1A1","ACTA2"], "Kupffer cell":["MARCO","CD5L"],
    "Macrophage (TAM)":["C1QA","CD68"], "Monocyte":["S100A8","FCN1"], "Neutrophil":["CSF3R","FPR1"],
    "cDC":["CLEC9A","CD1C"], "pDC":["LILRA4","PLD4"], "Mast cell":["TPSAB1","CPA3"],
    "B cell":["MS4A1","CD79A"], "Plasma cell":["MZB1","DERL3"], "CD8+ T cell":["CD8A","GZMK"],
    "CD4+ T cell":["IL7R","CD3D"], "T cell (resting/naive)":["CCR7","SELL"],
    "NK cell":["KLRF1","GNLY"], "Proliferating lymphocyte":["MKI67","TOP2A"],
}
DEFINING = {k:[g for g in v if g in present] for k,v in DEFINING.items()}

print("="*70)
print("CHECK 1 — counts / retention")
n = adata.n_obs
vc = adata.obs["cell_type"].value_counts()
print(f"  total cells: {n:,} (expected 239,810: {'OK' if n==239810 else 'MISMATCH'})")
print(f"  cell types: {adata.obs['cell_type'].nunique()} | smallest: {vc.idxmin()} = {vc.min()} cells")
small = vc[vc < 100]
print(f"  types <100 cells: {list(small.index) or 'none'}")

print("="*70)
print("CHECK 2 — metadata integrity")
nan_ct = adata.obs["cell_type"].isna().sum(); nan_cp = adata.obs["compartment"].isna().sum()
multi = adata.obs.groupby("leiden_r0.6", observed=True)["cell_type"].nunique()
print(f"  cell_type NaN: {nan_ct} | compartment NaN: {nan_cp}")
print(f"  clusters mapping to >1 cell type: {(multi>1).sum()} (must be 0)")

print("="*70)
print("CHECK 3 — marker specificity (each type's markers should peak in that type)")
allmarkers = sorted({g for v in DEFINING.values() for g in v})
sub = adata[:, allmarkers]
X = sub.X.toarray() if sp.issparse(sub.X) else np.asarray(sub.X)
df = pd.DataFrame(X, columns=allmarkers); df["ct"] = adata.obs["cell_type"].values
meanexpr = df.groupby("ct").mean()
meanexpr.to_csv(OUT / "qc_celltype_marker_means.csv")
npass = 0; flags = []
for ct, genes in DEFINING.items():
    if not genes: flags.append(f"{ct}: no defining marker in HVGs"); continue
    # for each defining gene, is THIS type in the top-3 expressors?
    ranks = []
    for g in genes:
        order = meanexpr[g].sort_values(ascending=False).index.tolist()
        ranks.append(order.index(ct) + 1 if ct in order else 99)
    best = min(ranks)
    ok = best <= 3
    npass += ok
    print(f"  {'PASS' if ok else 'FLAG'}  {ct:<32} {genes} -> best rank {best}")
    if not ok: flags.append(f"{ct}: defining markers not in top-3 (rank {best})")
print(f"  specificity: {npass}/{len(DEFINING)} cell types pass")

print("="*70)
print("CHECK 4 — fine-immune marker availability (for Stage 6b)")
fine = ["FOXP3","IL2RA","CTLA4","PDCD1","LAG3","HAVCR2","TOX","ENTPD1","CD4","CD8A","CD8B","CCR7","SELL"]
havefine = [g for g in fine if g in present]
print(f"  present in atlas HVGs: {havefine}")
print(f"  MISSING (limits resolution): {[g for g in fine if g not in present]}")

# heatmap (the defensible figure)
sc.pl.matrixplot(adata, DEFINING, groupby="cell_type", standard_scale="var",
                 show=False, save="qc_marker_heatmap.png", cmap="viridis")

verdict = "GREEN" if (n==239810 and nan_ct==0 and nan_cp==0 and (multi>1).sum()==0 and npass >= len(DEFINING)-2) else "REVIEW"
with open(OUT / "qc_verdict.txt", "w") as f:
    f.write(f"Stage 6 annotation QC verdict: {verdict}\n")
    f.write(f"cells={n}, types={adata.obs['cell_type'].nunique()}, specificity={npass}/{len(DEFINING)}\n")
    f.write(f"fine-immune markers present: {havefine}\n")
    f.write("flags:\n" + ("\n".join(" - "+x for x in flags) if flags else " none") + "\n")
print("="*70)
print(f"VERDICT: {verdict}  (specificity {npass}/{len(DEFINING)})")
if flags: print("flags:", flags)
