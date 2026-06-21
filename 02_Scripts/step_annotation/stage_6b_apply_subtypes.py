#!/usr/bin/env python
"""
Stage 6b (apply) — assign T/NK subtypes from the full-gene marker table, QC the key calls,
and propagate fine labels back to the atlas.

Subtype mapping (leiden_tnk -> subtype) is the manual consolidation of the 26 subclusters'
full-gene marker means (tnk_subcluster_marker_means.csv): CD3D for T vs NK, CD8A/B vs CD4/IL7R,
FOXP3/IL2RA/CTLA4 for Treg, PDCD1/LAG3/HAVCR2/TIGIT for exhausted CD8, CCR7/SELL for naive,
MKI67 for cycling.

Outputs (05_Outputs/annotation/tnk/):
  tnk_subtype_roster.csv          subtype -> n_cells, %HBV, subclusters
  tnk_subtype_by_etiology.csv     subtype x (HBV/Healthy) counts + % (thesis preview)
  tnk_qc.txt                      objective specificity QC for Treg + exhausted CD8
  plots/umap_tnk_subtype.png
And: 05_Outputs/annotation/atlas_annotated_v2.h5ad  (obs['cell_type_fine'] with immune subtypes)
"""
import numpy as np, pandas as pd, scanpy as sc
from pathlib import Path

np.random.seed(42)
try: pd.set_option("future.infer_string", False)
except Exception: pass
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
OUT = BASE / "05_Outputs/annotation/tnk"
sc.settings.figdir = str(OUT / "plots")

SUB = {
    "0":"Proliferating T/NK",
    "1":"CD8+ T (effector-memory)","7":"CD8+ T (effector-memory)","23":"CD8+ T (effector-memory)","25":"CD8+ T (effector-memory)",
    "5":"CD8+ T (cytotoxic)","8":"CD8+ T (cytotoxic)","9":"CD8+ T (cytotoxic)","10":"CD8+ T (cytotoxic)","11":"CD8+ T (cytotoxic)","13":"CD8+ T (cytotoxic)","19":"CD8+ T (cytotoxic)",
    "15":"CD8+ exhausted T",
    "4":"CD4+ T (naive/central)","17":"CD4+ T (naive/central)",
    "6":"CD4+ T (memory)","12":"CD4+ T (memory)",
    "18":"Regulatory T (Treg)",
    "2":"NK cell","3":"NK cell","20":"NK cell","21":"NK cell","22":"NK cell","24":"NK cell",
    "14":"Unresolved (CD3-low)","16":"Unresolved (CD3-low)",
}

tnk = sc.read_h5ad(OUT / "tnk_subclustered.h5ad")
tnk.obs["tnk_subtype"] = tnk.obs["leiden_tnk"].astype(str).map(SUB).astype("category")
assert tnk.obs["tnk_subtype"].isna().sum() == 0, "unmapped subclusters!"

roster = (tnk.obs.groupby("tnk_subtype", observed=True)
          .agg(n_cells=("tnk_subtype","size"),
               pct_HBV=("Etiology", lambda s: round(100*(s=="HBV-HCC").mean(),1)),
               subclusters=("leiden_tnk", lambda s: ",".join(sorted(s.unique(), key=int))))
          .sort_values("n_cells", ascending=False))
roster.to_csv(OUT / "tnk_subtype_roster.csv")
print("=== T/NK SUBTYPE ROSTER ===\n", roster.to_string())

counts = pd.crosstab(tnk.obs["tnk_subtype"], tnk.obs["Etiology"])
pct = (pd.crosstab(tnk.obs["tnk_subtype"], tnk.obs["Etiology"], normalize="columns")*100).round(2)
counts.join(pct, rsuffix="_pct").to_csv(OUT / "tnk_subtype_by_etiology.csv")
print("\n=== % of each etiology's T/NK cells (DESCRIPTIVE, not patient-tested) ===\n", pct.to_string())

# ---- objective QC of the two thesis-critical calls (full-gene markers) ----
def mean_by_subtype(gene):
    col = f"m_{gene}"
    return tnk.obs.groupby("tnk_subtype", observed=True)[col].mean() if col in tnk.obs else None
lines = []
treg_ok = exh_ok = False
fm = mean_by_subtype("FOXP3")
if fm is not None:
    top = fm.idxmax()
    treg_ok = top == "Regulatory T (Treg)"
    lines.append(f"FOXP3 highest in: {top} ({fm.max():.3f})  -> Treg specificity {'PASS' if treg_ok else 'FAIL'}")
for g in ["PDCD1","HAVCR2","LAG3","TIGIT"]:
    m = mean_by_subtype(g)
    if m is not None:
        lines.append(f"{g} highest in: {m.idxmax()} ({m.max():.3f})")
# exhausted: PDCD1 & HAVCR2 should peak in the exhausted cluster
exh_ok = (mean_by_subtype("PDCD1").idxmax()=="CD8+ exhausted T") and (mean_by_subtype("HAVCR2").idxmax()=="CD8+ exhausted T")
lines.append(f"Exhausted-CD8 specificity (PDCD1 & HAVCR2 both peak there): {'PASS' if exh_ok else 'REVIEW'}")
verdict = "GREEN" if (treg_ok and exh_ok) else "REVIEW"
(OUT / "tnk_qc.txt").write_text(f"Stage 6b QC verdict: {verdict}\n" + "\n".join(lines) + "\n")
print("\n=== 6b QC ===")
for l in lines: print(" ", l)
print(" VERDICT:", verdict)

sc.pl.umap(tnk, color="tnk_subtype", show=False, save="_tnk_subtype.png")

# ---- propagate fine labels to the full atlas ----
sub_map = dict(zip(tnk.obs_names, tnk.obs["tnk_subtype"].astype(str)))
def sanitize(a):
    a.obs.index = pd.Index(np.asarray(a.obs.index, dtype=object))
    a.var.index = pd.Index(np.asarray(a.var.index, dtype=object))
    for df in (a.obs, a.var):
        for c in list(df.columns):
            s = df[c]
            if isinstance(s.dtype, pd.CategoricalDtype): df[c] = pd.Categorical(np.asarray(s.astype(object), dtype=object))
            elif s.dtype == object or pd.api.types.is_string_dtype(s): df[c] = np.asarray(s.astype(object), dtype=object)
    return a
atlas = sc.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v1.h5ad")
fine = atlas.obs["cell_type"].astype(str).copy()
idx = atlas.obs_names.map(lambda n: sub_map.get(n))
fine = [idx[i] if idx[i] is not None else fine.iloc[i] for i in range(atlas.n_obs)]
atlas.obs["cell_type_fine"] = pd.Categorical(fine)
print("\nfine atlas cell types:", atlas.obs["cell_type_fine"].nunique())
sanitize(atlas); atlas.write_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v2.h5ad")
print("WROTE atlas_annotated_v2.h5ad")
print("STAGE 6b apply DONE")
