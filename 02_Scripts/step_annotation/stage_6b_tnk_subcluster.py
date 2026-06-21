#!/usr/bin/env python
"""
Stage 6b (compute) — T/NK immune subclustering with FULL-GENE markers.

The 3,000-HVG atlas lacks exhaustion markers (PDCD1/LAG3/HAVCR2/TOX/CD4 — see Stage 6 QC), so we:
  1. Subset the T/NK lymphoid cells from the annotated atlas (keeps the scVI latent for clustering).
  2. Pull a full-gene immune marker panel for exactly these cells from the per-dataset normalized
     files (atlas barcode = "<dataset>_<core>"; strip the prefix to match), so Tregs and exhausted
     CD8 are scored from real markers, not absence.
  3. Re-cluster on the scVI latent at higher resolution (subtype-level).
  4. Per subcluster: mean expression of the full panel -> the table used to assign subtypes.

Outputs (05_Outputs/annotation/tnk/):
  tnk_subclustered.h5ad            T/NK subset, obsm['X_scVI']+['X_umap'], obs['leiden_tnk'] + m_<gene>
  tnk_subcluster_marker_means.csv  subcluster x full-gene marker mean (assign subtypes from this)
  tnk_subcluster_sizes.csv         per subcluster size + %HBV + parent cell_type mix
  plots/umap_tnk_leiden.png, plots/dotplot_tnk_markers.png
"""
import gc, numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from pathlib import Path

sc.settings.verbosity = 1; np.random.seed(42)
try: pd.set_option("future.infer_string", False)
except Exception: pass
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
OUT = BASE / "05_Outputs/annotation/tnk"; (OUT / "plots").mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(OUT / "plots")
NORM = BASE / "05_Outputs/normalized"

TNK_TYPES = ["CD8+ T cell","CD4+ T cell","T cell (resting/naive)","NK cell","Proliferating lymphocyte"]
PANEL = ["PTPRC","CD3D","CD3E","CD3G","CD2","TRAC","CD8A","CD8B","CD4","IL7R","CCR7","SELL","TCF7",
         "FOXP3","IL2RA","CTLA4","IKZF2","TNFRSF4","TNFRSF18",
         "GZMK","GZMA","GZMB","GZMH","PRF1","NKG7","GNLY","IFNG",
         "PDCD1","LAG3","HAVCR2","TOX","TIGIT","ENTPD1","LAYN","CXCL13",
         "KLRF1","KLRD1","NCAM1","FCGR3A","XCL1","XCL2","KLRB1","CD160","FGFBP2",
         "SLC4A10","KLRG1","MKI67","TOP2A"]

# 1. subset T/NK from annotated atlas
adata = sc.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v1.h5ad")
tnk = adata[adata.obs["cell_type"].isin(TNK_TYPES)].copy()
del adata; gc.collect()
print(f"T/NK subset: {tnk.shape} | parent types: {tnk.obs['cell_type'].value_counts().to_dict()}")

# 2. pull full-gene panel for these cells from normalized files (strip 'dataset_' prefix)
markers = pd.DataFrame(np.nan, index=tnk.obs_names, columns=PANEL, dtype="float32")
for ds in tnk.obs["dataset"].astype(str).unique():
    names = tnk.obs_names[tnk.obs["dataset"].astype(str).values == ds]
    cores = [n[len(ds) + 1:] for n in names]                  # 'GSE140228_<core>' -> '<core>'
    norm = sc.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad")
    g = [x for x in PANEL if x in set(norm.var_names)]
    present_mask = np.isin(cores, norm.obs_names.values)
    if not present_mask.all():
        print(f"  WARN {ds}: {(~present_mask).sum()} cells not found in normalized; left NaN")
    cores_ok = list(np.asarray(cores)[present_mask]); names_ok = names[present_mask]
    nsub = norm[cores_ok, g]
    X = nsub.X.toarray() if sp.issparse(nsub.X) else np.asarray(nsub.X)
    markers.loc[names_ok, g] = X.astype("float32")
    print(f"  {ds}: pulled {len(g)} genes for {len(cores_ok)} cells")
    del norm, nsub; gc.collect()
for col in PANEL:
    tnk.obs[f"m_{col}"] = markers[col].values
ngot = markers.notna().any(axis=0).sum()
print(f"panel genes retrieved: {ngot}/{len(PANEL)} | exhaustion check -> "
      f"PDCD1 mean={np.nanmean(markers['PDCD1']):.3f}, TOX mean={np.nanmean(markers['TOX']):.3f}, FOXP3 mean={np.nanmean(markers['FOXP3']):.3f}")

# 3. re-cluster on the scVI latent (subtype resolution)
sc.pp.neighbors(tnk, use_rep="X_scVI", n_neighbors=15)
sc.tl.leiden(tnk, resolution=1.0, key_added="leiden_tnk", flavor="igraph", n_iterations=2, directed=False)
sc.tl.umap(tnk, random_state=42)
print(f"T/NK subclusters (leiden 1.0): {tnk.obs['leiden_tnk'].nunique()}")

# 4. per-subcluster marker means (the assignment table)
mcols = [f"m_{g}" for g in PANEL]
tbl = tnk.obs.groupby("leiden_tnk", observed=True)[mcols].mean().round(3)
tbl.columns = [c[2:] for c in tbl.columns]
tbl.to_csv(OUT / "tnk_subcluster_marker_means.csv")
sizes = tnk.obs.groupby("leiden_tnk", observed=True).agg(
    n_cells=("cell_type", "size"),
    pct_HBV=("Etiology", lambda s: round(100 * (s == "HBV-HCC").mean(), 1)),
    parent_mix=("cell_type", lambda s: s.value_counts().head(2).to_dict()))
sizes.to_csv(OUT / "tnk_subcluster_sizes.csv")

# plots
sc.pl.umap(tnk, color="leiden_tnk", legend_loc="on data", show=False, save="_tnk_leiden.png")
dot = {g: [g] for g in ["CD3D","CD4","CD8A","CD8B","IL7R","CCR7","FOXP3","IL2RA","CTLA4",
                         "GZMK","GZMB","PDCD1","LAG3","HAVCR2","TOX","TIGIT","NKG7","GNLY","KLRF1","MKI67"]
       if f"m_{g}" in tnk.obs.columns and tnk.obs[f"m_{g}"].notna().any()}
# build a temp var-based dotplot using the m_ obs as a matrix
import anndata as ad
mk_present = [g for g in PANEL if tnk.obs[f"m_{g}"].notna().any()]
expr = tnk.obs[[f"m_{g}" for g in mk_present]].fillna(0).values
tmp = ad.AnnData(X=expr, obs=tnk.obs[["leiden_tnk"]].copy(),
                 var=pd.DataFrame(index=mk_present))
sc.pl.dotplot(tmp, mk_present, groupby="leiden_tnk", show=False, save="tnk_markers.png", standard_scale="var")

def sanitize(a):
    a.obs.index = pd.Index(np.asarray(a.obs.index, dtype=object))
    a.var.index = pd.Index(np.asarray(a.var.index, dtype=object))
    for df in (a.obs, a.var):
        for c in list(df.columns):
            s = df[c]
            if isinstance(s.dtype, pd.CategoricalDtype): df[c] = pd.Categorical(np.asarray(s.astype(object), dtype=object))
            elif s.dtype == object or pd.api.types.is_string_dtype(s): df[c] = np.asarray(s.astype(object), dtype=object)
    return a
sanitize(tnk); tnk.write_h5ad(OUT / "tnk_subclustered.h5ad")
print("STAGE 6b compute DONE — subclusters:", tnk.obs["leiden_tnk"].nunique(), "| cells:", tnk.n_obs)
