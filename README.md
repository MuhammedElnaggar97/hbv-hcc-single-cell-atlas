# HBV-HCC single-cell RNA-seq atlas — analysis pipeline

Reproducible analysis code for an integrated single-cell RNA-sequencing atlas of **HBV-related hepatocellular carcinoma (HBV-HCC)**, characterising a myeloid-driven immunosuppressive niche and linking it to patient survival.

This repository is the companion code to the manuscript *"A single-cell atlas of the HBV-related hepatocellular carcinoma microenvironment reveals a myeloid-driven immunosuppressive niche linked to patient survival"* (in preparation).

## Data availability

- **Integrated, annotated atlas** (AnnData `.h5ad`, 239,810 cells): Zenodo — **DOI [10.5281/zenodo.20783204](https://doi.org/10.5281/zenodo.20783204)**.
- **Source single-cell datasets** (public, GEO): GSE112271, GSE124395, GSE129933, GSE136103, GSE140228, GSE149614, GSE151530, GSE156625, GSE282701.
- **External validation:** TCGA-LIHC expression + overall survival via the cBioPortal API.

No raw/large data files are stored in this repository — only code. Paths in the scripts point to a local `05_Outputs/` working tree that is reproduced by running the pipeline.

## Pipeline overview

Eight public datasets → QC → doublet removal → normalization → scVI integration → annotation → downstream statistics → external validation. Scripts are organised by stage under [`02_Scripts/`](02_Scripts/):

| Folder | Stage |
|---|---|
| `original_scripts/` | 1–2 · loading, sample-level metadata filtering, cell-level QC (MAD + biological ceiling) |
| `step_doublet/` | 3 · doublet detection (scDblFinder, per capture) |
| `step_normalize/` | 4 · library-size normalization + raw-count recovery |
| `step_preintegration/` | 4.5 · HVG selection, PCA, gene-harmonisation audit, sanity UMAP |
| `step_integration/` | 5 · scVI integration + numerical integration validation (scIB) |
| `step_scarches/` | 5.5 · scArches reference mapping of held-out cohorts |
| `step_annotation/` | 6 · Leiden clustering, cell-type annotation, T/NK subclustering, CellTypist concordance |
| `step_downstream/` | 7 · paired differential abundance, signatures, CellChat, pseudobulk DEG (edgeR), TCGA survival |
| `step_manuscript/` | tables, figures, reference handling |
| `utils/` | shared helpers |

`FULL_PIPELINE_mega.py` documents every stage in order as a single reference.

## Tech stack

- **Python:** Scanpy, AnnData, scVI-tools, scArches, harmonypy, scib-metrics, scikit-learn, pandas, NumPy, CellTypist (see `requirements.txt`).
- **R:** scDblFinder, edgeR, CellChat, Harmony (read-only h5ad).
- **Compute:** scVI training on a single GPU (Kaggle T4); all other steps on a local Apple-silicon Mac.

## Reproducibility

Random seeds are fixed (42) for integration, clustering and UMAP. scVI architecture: `n_latent=50`, `gene_likelihood="zinb"`, dataset as batch, platform as a categorical covariate. Full per-stage decisions and parameters are documented in the manuscript and its supplementary materials.

## Citing

If you use this code or the atlas, please cite the manuscript (in preparation) and the Zenodo dataset (DOI [10.5281/zenodo.20783204](https://doi.org/10.5281/zenodo.20783204)).

## AI-assisted analysis

Pipeline execution, code and figure generation were performed with AI assistance under the authors' scientific direction; all results were verified against reproducible scripts and standard tools.

## License

MIT — see [LICENSE](LICENSE).

## Authors

Muhammed Elnaggar, Mohamed Hamed — Faculty of Biotechnology, German University in Cairo (GUC), Cairo, Egypt.
