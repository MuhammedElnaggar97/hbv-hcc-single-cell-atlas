#!/usr/bin/env python
"""
Stage 7b (complement) — myeloid TAM / M2 immunosuppressive signature, tumor vs adjacent-normal, paired.

The agent's 7b covered CD8/CD4/NK; this adds the missing myeloid axis. Pulls suppressive-macrophage
genes (full gene set) for the myeloid cells (Kupffer / Macrophage-TAM / Monocyte) of the 4 paired
datasets, scores each cell (mean log-norm), per patient x tissue mean (>=20 cells), paired Wilcoxon.

Appends to 05_Outputs/downstream/stage7b_signature_results.csv ; plot plots/sig_TAM_M2.png
"""
import numpy as np, pandas as pd, scipy.stats as ss, anndata as ad
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

np.random.seed(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream"
MIN = 20
CONFIG = {
    "GSE140228": {"patient": "Donor",     "tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"patient": "patient",   "tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"patient": "patientno", "tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"patient": "patient_id","tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}
M2 = ["CD163","MRC1","MSR1","SPP1","TREM2","APOE","C1QA","C1QB","C1QC"]  # suppressive TAM / M2 program

atlas = ad.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v1.h5ad", backed="r")
mye = atlas.obs[atlas.obs["cell_type"].isin(["Kupffer cell","Macrophage (TAM)","Monocyte"])]
mye = mye[mye["dataset"].astype(str).isin(CONFIG)]
names = mye.index.values; datasets = mye["dataset"].astype(str).values
atlas.file.close()

score = pd.Series(np.nan, index=names, dtype="float32")
pat = np.array([None]*len(names), dtype=object); tis = np.array([None]*len(names), dtype=object)
for ds in set(datasets):
    m = datasets == ds; cores = [n[len(ds)+1:] for n in names[m]]
    norm = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad")
    g = [x for x in M2 if x in set(norm.var_names)]
    sub = norm[cores, g]; X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    score.loc[names[m]] = X.mean(axis=1).astype("float32")
    o = norm.obs
    pat[m] = [f"{ds}|{x}" for x in o[CONFIG[ds]["patient"]].astype(str).reindex(cores).values]
    tis[m] = o[CONFIG[ds]["tissue"]].astype(str).reindex(cores).map(CONFIG[ds]["map"]).values
    del norm

df = pd.DataFrame({"patient_uid": pat, "tissue_group": tis, "score": score.values})
df = df[df["tissue_group"].isin(["Tumor","Normal"])]
g = df.groupby(["patient_uid","tissue_group"]).agg(s=("score","mean"), n=("score","size")).reset_index()
g = g[g["n"] >= MIN]
w = g.pivot(index="patient_uid", columns="tissue_group", values="s").dropna(subset=["Tumor","Normal"])
stat, p = ss.wilcoxon(w["Tumor"].values, w["Normal"].values)
print(f"TAM/M2 suppressive score (myeloid): n_pairs={len(w)}  tumor={w['Tumor'].mean():.3f}  normal={w['Normal'].mean():.3f}  p={p:.4g}")

# append to results csv
res = pd.read_csv(OUT / "stage7b_signature_results.csv")
res = pd.concat([res, pd.DataFrame([{
    "signature": "TAM_M2_suppressive", "compartment": "Myeloid", "n_pairs": len(w),
    "mean_tumor": round(float(w["Tumor"].mean()),3), "mean_normal": round(float(w["Normal"].mean()),3),
    "diff_T_minus_N": round(float((w["Tumor"]-w["Normal"]).mean()),3),
    "direction": "up in tumor" if w["Tumor"].mean()>w["Normal"].mean() else "down in tumor",
    "p_value": p, "p_adj_BH": np.nan}])], ignore_index=True)
res.to_csv(OUT / "stage7b_signature_results.csv", index=False)

fig, ax = plt.subplots(figsize=(3.2,4))
for a,b in zip(w["Normal"], w["Tumor"]): ax.plot([0,1],[a,b],color="grey",alpha=.5,lw=.8,marker="o",ms=3)
ax.boxplot([w["Normal"], w["Tumor"]], positions=[0,1], widths=.5, showfliers=False)
ax.set_xticks([0,1]); ax.set_xticklabels(["Adjacent\nnormal","Tumor"]); ax.set_ylabel("mean log-norm")
ax.set_title("TAM / M2 suppressive (myeloid)", fontsize=9); ax.text(.5,.97,f"p={p:.1e}",ha="center",va="top",transform=ax.transAxes,fontsize=8)
fig.tight_layout(); fig.savefig(OUT/"plots"/"sig_TAM_M2.png", dpi=150); plt.close(fig)
print("STAGE 7b-myeloid DONE")
