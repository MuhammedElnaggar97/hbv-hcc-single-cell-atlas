#!/usr/bin/env python
"""
Stage 5.5b — scArches reference mapping  (THESIS version, RUN ON KAGGLE, GPU T4).

Maps the independent HEALTHY cohort (GSE129933, 360 cells) onto the FROZEN scVI reference
(n_latent=50) from Stage 5, WITHOUT retraining the reference (Lotfollahi et al. 2021).
Purpose: validate that the atlas accepts an independent healthy cohort — a reference-mapping
sanity check for the thesis.

(The HBV-negative comparator for the future paper is handled separately in ../../_paper_track/.)

INPUTS — upload these three into ONE Kaggle dataset (any name); the script auto-finds them:
  scvi_model/model.pt                  trained reference model directory
  query_healthy_GSE129933.h5ad         360 healthy cells x 3,000 genes, raw counts in .layers["counts"]
  ref_latent_obs.h5ad                  reference X_scVI (239,810 x 50) + obs labels

OUTPUTS (to /kaggle/working — download after the run):
  query_mapped_scvi.h5ad               healthy cells with obsm["X_scVI"]
  extended_atlas_scarches.h5ad         reference + healthy cohort in one shared latent + UMAP
  plots/umap_ext_*.png                 coloured by atlas_role / Etiology
  scarches_qc_report.md                counts + mapping-sanity table  <-- SEND ME THIS

⚠️  scvi-tools VERSION MUST MATCH the version that trained Stage 5 (the #1 failure mode).
    First Kaggle cell:  !pip -q install scvi-tools scanpy leidenalg scikit-misc
"""
import numpy as np, pandas as pd, scipy.sparse as sp
import scanpy as sc, anndata as ad
from pathlib import Path
import scvi, torch
from sklearn.neighbors import KNeighborsClassifier

sc.settings.seed = 42
scvi.settings.seed = 42
import glob, os
OUT = Path("/kaggle/working"); (OUT / "plots").mkdir(parents=True, exist_ok=True)
sc.settings.figdir = str(OUT / "plots")
print("GPU available:", torch.cuda.is_available())

# Auto-find the three inputs anywhere under /kaggle/input (robust to dataset name + nesting).
def _find(name):
    hits = sorted(glob.glob(f"/kaggle/input/**/{name}", recursive=True))
    assert hits, f"could not find '{name}' under /kaggle/input — is it really in your Kaggle dataset?"
    print("found:", hits[0]); return hits[0]

QUERY_PATH    = _find("query_healthy_GSE129933.h5ad")
REF_PATH      = _find("ref_latent_obs.h5ad")
REF_MODEL_DIR = os.path.dirname(_find("model.pt"))   # the scvi_model folder, wherever it landed

# ---------- 1. scArches surgery: map the healthy cohort onto the frozen reference ----------
query = sc.read_h5ad(QUERY_PATH)
print("query (healthy):", query.shape)

scvi.model.SCVI.prepare_query_anndata(query, REF_MODEL_DIR)      # align genes to model (no-op: pre-aligned)
vae_q = scvi.model.SCVI.load_query_data(query, REF_MODEL_DIR)    # surgery: freezes reference, adds new-batch node
vae_q.train(
    max_epochs=200,
    plan_kwargs={"weight_decay": 0.0},                          # standard scArches
    early_stopping=True, early_stopping_patience=20, check_val_every_n_epoch=5,
)
query.obsm["X_scVI"] = vae_q.get_latent_representation()
query.write_h5ad(OUT / "query_mapped_scvi.h5ad")
print("surgery done — query latent:", query.obsm["X_scVI"].shape)

# ---------- 2. build the extended atlas (reference + mapped healthy cohort) ----------
ref = sc.read_h5ad(REF_PATH)
ext_obs = pd.concat(
    [ref.obs.assign(atlas_role="reference"), query.obs.assign(atlas_role="query_healthy")],
    axis=0, join="outer",
)
ext = ad.AnnData(X=sp.csr_matrix((ext_obs.shape[0], 1), dtype="float32"), obs=ext_obs)
ext.obsm["X_scVI"] = np.vstack([ref.obsm["X_scVI"], query.obsm["X_scVI"]]).astype("float32")
ext.obs_names_make_unique()
print("extended atlas:", ext.shape)
sc.pp.neighbors(ext, use_rep="X_scVI", n_neighbors=15)
sc.tl.umap(ext, random_state=42)

# ---------- 3. mapping sanity: does the healthy cohort fall near reference healthy cells? ----------
etio = "Etiology" if "Etiology" in ref.obs.columns else "etiology"
knn = KNeighborsClassifier(n_neighbors=30).fit(ref.obsm["X_scVI"], ref.obs[etio].astype(str).values)
qpred = knn.predict(query.obsm["X_scVI"])
sanity = (pd.Series(qpred).value_counts(normalize=True) * 100).round(1)
print("healthy cohort -> nearest reference etiology (%):\n", sanity)

# ---------- 4. plots + QC report ----------
for color in ["atlas_role", etio]:
    sc.pl.umap(ext, color=color, show=False, save=f"_ext_{color}.png")

with open(OUT / "scarches_qc_report.md", "w") as f:
    f.write("# Stage 5.5 — scArches mapping QC (thesis: healthy validation)\n\n")
    f.write(f"- Reference cells: {ref.n_obs:,}\n- Healthy query cells: {query.n_obs:,}\n")
    f.write(f"- Extended atlas: {ext.n_obs:,}\n\n")
    f.write("## Mapping sanity — where the healthy cohort landed (nearest reference etiology, %)\n\n")
    f.write(sanity.to_frame("percent").to_markdown() + "\n\n")
    f.write("PASS if most healthy cells land on reference **Healthy**. A large fraction landing "
            "on HBV-HCC would mean the mapping put healthy cells in diseased neighbourhoods — a flag.\n")

ext.write_h5ad(OUT / "extended_atlas_scarches.h5ad")
print("STAGE 5.5b DONE — extended atlas:", f"{ext.n_obs:,}", "cells")
