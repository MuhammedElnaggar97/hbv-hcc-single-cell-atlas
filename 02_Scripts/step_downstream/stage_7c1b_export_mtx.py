#!/usr/bin/env python
"""Stage 7c (step 1b) — export the built Tumor/Normal h5ads to Matrix Market (genes x cells) for CellChat.
Avoids the zellkonverter transposition bug; .mtx is unambiguous."""
import scipy.io, scipy.sparse as sp, scanpy as sc
from pathlib import Path
OUT = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ") / "05_Outputs/downstream/cellchat_input"
for tg in ["Tumor", "Normal"]:
    a = sc.read_h5ad(OUT / f"{tg}.h5ad")
    Xt = sp.csr_matrix(a.X.astype("float32")).T.tocsr()    # genes x cells, log-norm (coerce object->float)
    print("  X max:", round(float(Xt.max()), 2))
    scipy.io.mmwrite(str(OUT / f"{tg}_matrix.mtx"), Xt, field="real")
    (OUT / f"{tg}_genes.txt").write_text("\n".join(map(str, a.var_names)))
    (OUT / f"{tg}_barcodes.txt").write_text("\n".join(map(str, a.obs_names)))
    a.obs[["cellchat_label"]].to_csv(OUT / f"{tg}_meta.csv")
    print(tg, "->", Xt.shape, "(genes x cells)")
print("MTX export DONE")
