#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
GSE136103 doublet re-check (export step).

Context: GSE136103 was mislabelled SmartSeq2 (it is 10x Chromium 3' v2) and was therefore
SKIPPED by scDblFinder in Stage 3. This exports its raw counts + per-capture (GSM) labels so R
can run scDblFinder the correct way (per capture) and quantify the doublets that were never removed.

READ-ONLY on the h5ad. Writes only to 05_Outputs/gse136103_doublet_recheck/. Counts go out as a
Matrix-Market .mtx (genes x cells) + CSVs; R reads those and writes CSV results (no h5ad from R).
"""
import os, numpy as np, scanpy as sc, scipy.io, scipy.sparse as sp, pandas as pd
np.random.seed(42)

IN  = "05_Outputs/doublet_labeled/GSE136103_metadata_fixed.h5ad"   # 32,166 atlas cells, raw counts
OUT = "05_Outputs/gse136103_doublet_recheck"
os.makedirs(OUT, exist_ok=True)

a = sc.read_h5ad(IN)                      # READ ONLY
print("shape (cells x genes):", a.shape)
X = sp.csr_matrix(a.layers["counts"])
print("counts dtype:", X.dtype, "min:", X.min(), "max:", X.max(),
      "integer:", float(X.data.max()) == int(X.data.max()) if X.nnz else True)

bc  = a.obs_names.to_numpy().astype(str)
cap = np.array([b.split("_")[0] for b in bc])   # GSM prefix = capture
vc  = pd.Series(cap).value_counts()
print(f"\n{len(vc)} captures (GSMs):")
print(vc.to_string())

# genes x cells for SingleCellExperiment
scipy.io.mmwrite(os.path.join(OUT, "counts_genes_x_cells.mtx"), X.T.tocoo())
pd.DataFrame({"barcode": bc, "capture": cap}).to_csv(os.path.join(OUT, "cells.csv"), index=False)
pd.DataFrame({"gene": a.var_names.to_numpy().astype(str)}).to_csv(os.path.join(OUT, "genes.csv"), index=False)
print("\nexported ->", OUT)
