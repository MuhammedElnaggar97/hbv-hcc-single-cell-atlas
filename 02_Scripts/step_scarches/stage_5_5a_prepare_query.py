#!/usr/bin/env python
"""
Stage 5.5a — Prepare reserved query cohorts for scArches mapping.

Runs LOCALLY with anndata only (no scvi-tools, no GPU). It does the cheap, safe prep
so the GPU surgery (5.5b, on Kaggle) gets clean, small, correctly-shaped inputs.

What it does:
  1. Reads the reference's 3,000-HVG gene order (the genes the frozen scVI model knows).
  2. For each reserved cohort (GSE129933 healthy; GSE282701 Non-B / HBV-negative):
       - adds the model covariate columns it is missing: dataset, Platform, Etiology, batch_id
       - reindexes its genes to the model's exact 3,000 HVGs (zero-filling any it lacks)
       - keeps raw integer counts in .layers["counts"] (scVI consumes these)
  3. Concatenates the two into one query AnnData.
  4. Exports a tiny reference-latent file (X_scVI + obs only) so 5.5b can build the
     extended atlas without re-uploading the full 1.5 GB integrated atlas.

Outputs (all small, ready to upload to Kaggle):
  05_Outputs/scarches_prep/query_prepped_for_scarches.h5ad   <- the two cohorts, 3,000 genes
  05_Outputs/scarches_prep/ref_latent_obs.h5ad               <- reference X_scVI + obs
  05_Outputs/scarches_prep/prep_log.csv                      <- per-cohort prep stats

Writes only NEW files. Never touches raw or stage files.
"""
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad
from pathlib import Path

try:
    pd.set_option("future.infer_string", False)  # avoid ArrowStringArray (anndata can't write it) — CLAUDE.md
except Exception:
    pass
np.random.seed(42)


def sanitize_for_h5ad(a):
    """Coerce obs/var indices and string/categorical columns to plain object dtype so the
    anndata h5ad writer accepts them (pandas ArrowStringArray is unwriteable). See CLAUDE.md."""
    a.obs.index = pd.Index([str(x) for x in a.obs.index], dtype=object)
    a.var.index = pd.Index([str(x) for x in a.var.index], dtype=object)
    for df in (a.obs, a.var):
        for c in list(df.columns):
            s = df[c]
            if isinstance(s.dtype, pd.CategoricalDtype):
                df[c] = pd.Categorical([None if pd.isna(x) else str(x) for x in s])
            elif s.dtype == object or pd.api.types.is_string_dtype(s):
                df[c] = np.asarray([None if pd.isna(x) else str(x) for x in s], dtype=object)
    return a
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")  # note trailing space
REF_ATLAS_HVG  = BASE / "05_Outputs/kaggle_upload/atlas_primary_8_hvg_for_scvi.h5ad"     # model gene order
REF_INTEGRATED = BASE / "05_Outputs/Kaggle_output/latent 50/atlas_integrated_scvi.h5ad"  # has obsm['X_scVI']
Q1 = BASE / "05_Outputs/normalized/GSE129933_metadata_fixed.h5ad"
Q2 = BASE / "05_Outputs/normalized/GSE282701_nonB_HCC.h5ad"
OUT = BASE / "05_Outputs/scarches_prep"; OUT.mkdir(exist_ok=True)

# --- 1. model gene order (the 3,000 HVGs the reference was trained on) ---
ref_var = ad.read_h5ad(REF_ATLAS_HVG, backed="r").var_names.tolist()
assert len(ref_var) == 3000, f"expected 3000 ref HVGs, got {len(ref_var)}"
print(f"[ref] model knows {len(ref_var)} genes")

def align_to_ref(adata, genes):
    """Reindex adata columns to `genes` order, zero-filling genes it lacks. Returns (X, counts, n_present)."""
    idx = {g: i for i, g in enumerate(adata.var_names)}
    src = [idx[g] for g in genes if g in idx]            # source column for each present gene
    dst = np.asarray([j for j, g in enumerate(genes) if g in idx])  # its destination position
    def remap(M):
        M = sp.csr_matrix(M)[:, src].tocoo()
        return sp.coo_matrix((M.data, (M.row, dst[M.col])), shape=(adata.n_obs, len(genes))).tocsr()
    return remap(adata.X), remap(adata.layers["counts"]), len(src)

def prep_query(path, dataset, platform, etiology):
    a = ad.read_h5ad(path)
    assert "counts" in a.layers, f"{dataset}: no counts layer"
    Xx, Xc, npres = align_to_ref(a, ref_var)
    obs = a.obs.copy()
    obs["dataset"], obs["Platform"], obs["Etiology"], obs["batch_id"] = dataset, platform, etiology, dataset
    q = ad.AnnData(X=Xx, obs=obs, var=pd.DataFrame(index=ref_var))
    q.layers["counts"] = Xc
    chk = q.layers["counts"][:50].toarray()
    assert np.allclose(chk, np.round(chk)), f"{dataset}: counts not integer after align"
    print(f"[{dataset}] {a.shape} -> {q.shape} | HVGs present {npres}/3000 ({100*npres/3000:.1f}%)")
    return q, npres

q1, p1 = prep_query(Q1, "GSE129933",       "10x",     "Healthy")
q2, p2 = prep_query(Q2, "GSE282701_nonB",  "SeekOne", "Non-B-HCC")

# keep a compatible, minimal obs schema so concat is clean
keep = ["dataset","Platform","Etiology","batch_id","sample_id","patient_id","tissue",
        "n_genes_by_counts","total_counts","pct_counts_mt","doublet_score","doublet_class"]
for q in (q1, q2):
    q.obs = q.obs[[c for c in keep if c in q.obs.columns]].copy()

query = ad.concat([q1, q2], join="outer", label="query_source",
                  keys=["GSE129933","GSE282701_nonB"], index_unique="-")
assert "counts" in query.layers, "counts layer lost in concat"
print(f"[query] concatenated -> {query.shape} | {query.obs.dataset.value_counts().to_dict()}")
sanitize_for_h5ad(query)
query.write_h5ad(OUT / "query_prepped_for_scarches.h5ad")
print("WROTE", OUT / "query_prepped_for_scarches.h5ad")

# --- 2. tiny reference latent + obs (so 5.5b builds the extended atlas without the full atlas) ---
r = ad.read_h5ad(REF_INTEGRATED, backed="r")
key = next((k for k in ("X_scVI","X_scvi","X_scANVI") if k in r.obsm), None)
assert key, f"no scVI latent found in obsm: {list(r.obsm.keys())}"
ref_small = ad.AnnData(X=sp.csr_matrix((r.n_obs, 1), dtype="float32"), obs=r.obs.copy())
ref_small.obsm["X_scVI"] = np.asarray(r.obsm[key], dtype="float32")
sanitize_for_h5ad(ref_small)
ref_small.write_h5ad(OUT / "ref_latent_obs.h5ad")
print("WROTE", OUT / "ref_latent_obs.h5ad", "| ref latent", ref_small.obsm["X_scVI"].shape)

pd.DataFrame([
    {"cohort":"GSE129933","role":"healthy validation","cells":int(q1.n_obs),"hvgs_present":int(p1),"hvgs_pct":round(100*p1/3000,1)},
    {"cohort":"GSE282701_nonB","role":"Design B (HBV-negative) comparator","cells":int(q2.n_obs),"hvgs_present":int(p2),"hvgs_pct":round(100*p2/3000,1)},
]).to_csv(OUT / "prep_log.csv", index=False)
print("STAGE 5.5a DONE")
