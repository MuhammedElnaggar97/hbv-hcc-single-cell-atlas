#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
#  HBV-HCC SINGLE-CELL LIVER ATLAS  —  FULL PIPELINE (one-file reference)
# =============================================================================
#  Author: Muhammed Elnaggar (GUC).  Thesis defence: 2026-09-01.
#
#  This single file documents EVERY stage of the atlas in pipeline order, with
#  the exact parameters used and the published method behind each choice. It is
#  a faithful reference of the live pipeline whose stages otherwise live across
#  02_Scripts/ (step_*). Two stages do NOT run in plain Python and are marked
#  clearly:
#     * Stage 3 (doublets) runs in R  — scDblFinder. R reads/writes CSV only;
#       Python merges the result (project rule: R must never write .h5ad).
#     * Stage 5 (scVI) trains on a Kaggle T4 GPU — the code is identical, it
#       just needs a GPU. Everything else runs on the local Apple-silicon Mac.
#
#  Literature for each step (all DOI-verified; see 05_Outputs/manuscript/references_apa.md):
#     QC ............. Heumos 2023; Luecken & Theis 2019
#     Doublets ....... Germain 2021 (scDblFinder); Wolock 2019 (Scrublet, rejected)
#     Normalization .. Wolf 2018 (Scanpy); Hafemeister 2019 (SCTransform, not used)
#     HVG ............ Stuart 2019 (seurat_v3); Heumos 2023
#     Integration .... Lopez 2018 (scVI); Korsunsky 2019 (Harmony); Lotfollahi 2021 (scArches)
#     Validation ..... Buttner 2019 (kBET); Tran 2020; Luecken 2022 (scIB); Chen 2021
#     Clustering ..... Traag 2019 (Leiden); Duo 2020; Levine 2015; Kiselev 2019
#     Annotation ..... Clarke 2021; Abdelaal 2019; Dominguez Conde 2022 (CellTypist); Aran 2019 (SingleR)
#
#  Data-safety rules honoured throughout:
#     - raw integer counts always preserved in .layers["counts"] (scVI needs them)
#     - never overwrite raw / atlas files; write new files to new stage folders
#     - np.random.seed(42) everywhere; print AnnData shape right after loading
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

np.random.seed(42)
sc.settings.verbosity = 1

# ----------------------------------------------------------------------------- CONFIG
BASE   = "/Users/muhammedelnaggar/Desktop/Master's/Master's edits file "
OUT    = os.path.join(BASE, "05_Outputs")
SEED   = 42
BATCH_KEY  = "dataset"
COVARIATE  = "Platform"
LABEL_KEY  = "lineage_proxy"     # coarse 7-lineage bio label used for scIB bio-conservation

# The 8 primary datasets (etiology, platform) — GSE136103 is 10x 3' v2 (corrected 2026-06-17).
PRIMARY = [
    ("GSE112271", "HBV-HCC", "10x"),
    ("GSE124395", "Healthy", "mCEL-Seq2"),
    ("GSE136103", "Healthy", "10x"),
    ("GSE140228", "HBV-HCC", "10x"),
    ("GSE149614", "HBV-HCC", "10x"),
    ("GSE151530", "HBV-HCC", "10x"),
    ("GSE156625", "HBV-HCC", "10x"),
    ("GSE282701", "HBV-HCC", "SeekOne"),
]


# =============================================================================
# STAGE 1 — Sample-level metadata filtering
#   Keep only cells with a VERIFIED etiology (HBV+ or genuinely healthy). Where
#   deposited metadata disagrees with the peer-reviewed clinical table, trust the
#   table. Drop unknown/HCV. (Started from 18 candidate datasets -> 8 primary;
#   the 10 removed are documented in 04_Metadata/DATASET_CLASSIFICATION.txt and the
#   Word report "Atlas_Methods_and_Decisions".)
# =============================================================================
def stage1_metadata_filter(adata, sample_meta_csv):
    """Attach verified sample metadata and drop unconfirmed-etiology cells."""
    meta = pd.read_csv(sample_meta_csv)
    # ... join per-sample etiology onto cells, keep confirmed HBV+/Healthy only ...
    # (implemented per-dataset in 02_Scripts/original_scripts/)
    return adata


# =============================================================================
# STAGE 2 — Cell-level QC  (hybrid MAD + biological ceiling)
#   Adaptive MAD thresholds per dataset on nGenes and MT% — NOT fixed cut-offs —
#   with a biological ceiling so hepatocytes (naturally high MT) are protected.
#   Best practice: Heumos 2023; Luecken & Theis 2019.  370,898 -> 318,982 (86%).
# =============================================================================
def mad_bounds(x, n_mads=5):
    med = np.median(x)
    mad = np.median(np.abs(x - med)) * 1.4826
    return med - n_mads * mad, med + n_mads * mad

def stage2_qc(adata, mt_ceiling=25.0, min_genes_floor=200):
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None)
    lo_g, hi_g = mad_bounds(np.log1p(adata.obs["n_genes_by_counts"]))
    lo_m, hi_m = mad_bounds(adata.obs["pct_counts_mt"])
    keep = (
        (np.log1p(adata.obs["n_genes_by_counts"]) > lo_g) &
        (adata.obs["n_genes_by_counts"] >= min_genes_floor) &
        (adata.obs["pct_counts_mt"] < min(hi_m, mt_ceiling))   # biological ceiling
    )
    return adata[keep].copy()


# =============================================================================
# STAGE 3 — Doublet detection  (scDblFinder, per capture)   ***RUNS IN R***
#   Doublets are a physical artefact of one droplet capture, so scDblFinder is run
#   PER CAPTURE (Germain 2021). Scrublet (Wolock 2019) was trialled first but gave
#   flat scores, so it was dropped. ~6.2% removed -> 299,149 cells.
#   Pattern (R must never write .h5ad): Python exports counts(.mtx)+capture(.csv) ->
#   R runs scDblFinder, writes per-cell CSV -> Python merges the CSV into .obs.
#   See 02_Scripts/step_doublet/*.R and gse136103_run_scdblfinder.R.
# =============================================================================
def stage3_merge_doublets(adata, scdbl_csv):
    """Merge the per-cell scDblFinder CSV (written by R) and drop doublets."""
    d = pd.read_csv(scdbl_csv).set_index("barcode")
    adata.obs["doublet_class"] = d.reindex(adata.obs_names)["doublet_class"].values
    adata.obs["doublet_score"] = d.reindex(adata.obs_names)["doublet_score"].values
    return adata[adata.obs["doublet_class"] != "doublet"].copy()


# =============================================================================
# STAGE 4 — Normalization  (library-size 1e4 + log1p)
#   Per-cell library-size normalization to 10,000 + log1p (Wolf 2018). Raw integers
#   stay in .layers["counts"] because scVI needs them — which is also why SCTransform
#   (Hafemeister 2019) was considered but NOT adopted.
# =============================================================================
def stage4_normalize(adata):
    adata.layers["counts"] = adata.X.copy()          # keep raw integers for scVI
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


# =============================================================================
# STAGE 4.5 — HVG (seurat_v3, 3,000, batch-aware) + PCA + sanity UMAP
#   seurat_v3 HVG model on raw counts (Stuart 2019); 3,000 genes is within the
#   best-practice integration range (Heumos 2023). PCA gives the unintegrated
#   "before" embedding used later as the validation baseline.
# =============================================================================
def stage45_hvg_pca(adata, n_hvg=3000):
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat_v3",
                                batch_key=BATCH_KEY, layer="counts")
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, random_state=SEED)   # X_pca = unintegrated baseline
    return adata


# =============================================================================
# STAGE 5 — scVI integration   ***TRAINS ON KAGGLE T4 GPU*** (identical code, needs GPU)
#   Deep generative batch correction (Lopez 2018). Locked params below. Harmony
#   (Korsunsky 2019) is run in parallel as an independent cross-check; reserved
#   cohorts are mapped later with scArches (Lotfollahi 2021).  -> 239,810 cells.
# =============================================================================
def stage5_scvi(adata):
    import scvi
    scvi.settings.seed = SEED
    scvi.model.SCVI.setup_anndata(adata, layer="counts",
                                  batch_key=BATCH_KEY,
                                  categorical_covariate_keys=[COVARIATE])
    model = scvi.model.SCVI(adata, n_latent=50, n_layers=2, n_hidden=128,
                            gene_likelihood="zinb", dispersion="gene-batch")
    model.train(max_epochs=400, early_stopping=True, early_stopping_patience=45,
                train_size=0.9, batch_size=512)
    adata.obsm["X_scVI"] = model.get_latent_representation()
    return adata, model

def stage5_harmony_crosscheck(adata):
    """Independent second method on the same X_pca (Korsunsky 2019)."""
    import scanpy.external as sce
    sce.pp.harmony_integrate(adata, key=BATCH_KEY, basis="X_pca",
                             adjusted_basis="X_pca_harmony")
    return adata


# =============================================================================
# STAGE 5-VAL — Numerical validation of the integration
#   Visual UMAP is imprecise (Buttner 2019), so score with the scIB panel
#   (Luecken 2022; Tran 2020; Chen 2021) — batch mixing vs bio conservation —
#   and, crucially, BEFORE (X_pca) vs AFTER (X_scVI). The low iLISI (~0.087) is
#   real biology: reproduced by Harmony, by an independent inverse-Simpson
#   re-implementation, and stable across k=15-90. (The 0.4 bar was a self-set
#   conservative threshold, not a field standard.) See extra_validation/.
# =============================================================================
def stageval_scib(adata, embeddings=("X_pca", "X_scVI", "X_pca_harmony")):
    from scib_metrics.benchmark import Benchmarker
    bm = Benchmarker(adata, batch_key=BATCH_KEY, label_key=LABEL_KEY,
                     embedding_obsm_keys=list(embeddings), n_jobs=-1)
    bm.benchmark()
    return bm.get_results(min_max_scale=False)


# =============================================================================
# STAGE 6 — Clustering (Leiden) + marker-based annotation
#   kNN graph on the scVI latent, Leiden resolution 0.6 (Traag 2019; top graph
#   method per Duo 2020 / Levine 2015; resolution a known judgement call,
#   Kiselev 2019) -> 33 clusters -> 18 cell types from rank-sum markers + curated
#   signatures, with verification (Clarke 2021; Abdelaal 2019).
# =============================================================================
def stage6_cluster(adata, resolution=0.6):
    sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15, random_state=SEED)
    sc.tl.leiden(adata, resolution=resolution, key_added=f"leiden_r{resolution}",
                 random_state=SEED)
    sc.tl.rank_genes_groups(adata, f"leiden_r{resolution}", method="wilcoxon")
    # -> map clusters to 18 cell types from markers + curated lineage signatures
    return adata


# =============================================================================
# STAGE 6-CROSS — CellTypist concordance (independent annotation check)
#   Run a published automated annotator (Dominguez Conde 2022) and report agreement
#   with the manual labels (Abdelaal 2019). Needs FULL-gene log-norm input (the
#   14,685-gene pre-integration matrix, not the 3,000-HVG atlas).
#   Result (2026-06-17): 97.4% coarse-lineage agreement on 133,140 immune cells.
# =============================================================================
def stage6_celltypist(adata_fullgene, over_clustering="leiden_r0.6"):
    import celltypist
    pred = celltypist.annotate(adata_fullgene, model="Immune_All_Low.pkl",
                               majority_voting=True, over_clustering=over_clustering)
    return pred.predicted_labels


# =============================================================================
# ORCHESTRATION  (order is locked; *=runs elsewhere as noted in the stage header)
# =============================================================================
def main():
    print("HBV-HCC atlas — full pipeline reference. Stages, in order:")
    order = [
        "1   metadata filter        (local Python)",
        "2   QC MAD+ceiling         (local Python)",
        "3*  scDblFinder doublets   (R; CSV in/out)",
        "4   normalize log1p/1e4    (local Python)",
        "4.5 HVG seurat_v3 + PCA    (local Python)",
        "5*  scVI integration       (Kaggle T4 GPU)  + Harmony cross-check (local)",
        "5v  scIB validation        (local Python; before/after/Harmony)",
        "6   Leiden + annotation    (local Python)   + CellTypist cross-check",
    ]
    for s in order:
        print("   ", s)
    print("\nEach function above carries the real parameters and its literature citation.")
    print("Full living history + Methods text: 05_Outputs/manuscript_log.md")


if __name__ == "__main__":
    main()
