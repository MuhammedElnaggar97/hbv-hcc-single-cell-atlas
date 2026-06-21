#!/usr/bin/env python
"""
Stage 7b — Functional state signatures: do tumor T/NK cells become more exhausted / less cytotoxic
than the SAME patient's adjacent-normal T/NK cells? (Complements the 7a abundance shifts.)

Reuses the full-gene markers already pulled in 6b (tnk_subclustered.h5ad, obs 'm_<gene>'), attaches the
tumor/adjacent-normal + patient labels (4 paired datasets, as in 7a), scores each cell, then paired
Wilcoxon (tumor vs normal) on per-patient mean scores within the relevant compartment.

Signatures (mean log-norm expression of member genes):
  Exhaustion  = PDCD1, LAG3, HAVCR2, TIGIT, TOX, ENTPD1, LAYN   (tested on CD8 T cells)
  Cytotoxicity= GZMA, GZMB, GZMK, PRF1, NKG7, GNLY, IFNG        (tested on CD8 T + NK)
  Treg/suppr. = FOXP3, IL2RA, CTLA4, TIGIT, IKZF2, TNFRSF18     (tested on CD4 T cells)

Outputs (05_Outputs/downstream/):
  stage7b_signature_results.csv   signature x compartment: n_pairs, tumor/normal mean, diff, p, FDR
  plots/sig_<name>.png            paired boxplots
"""
import numpy as np, pandas as pd, scipy.stats as ss, anndata as ad
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

np.random.seed(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream"; (OUT / "plots").mkdir(parents=True, exist_ok=True)
MIN = 20  # min cells of the relevant compartment per patient x tissue

CONFIG = {
    "GSE140228": {"patient": "Donor",     "tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"patient": "patient",   "tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"patient": "patientno", "tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"patient": "patient_id","tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}
SIGS = {
    "Exhaustion":   (["PDCD1","LAG3","HAVCR2","TIGIT","TOX","ENTPD1","LAYN"], "CD8"),
    "Cytotoxicity": (["GZMA","GZMB","GZMK","PRF1","NKG7","GNLY","IFNG"],      "CD8_NK"),
    "Treg_suppression": (["FOXP3","IL2RA","CTLA4","TIGIT","IKZF2","TNFRSF18"], "CD4"),
}
COMPART = {
    "CD8":    ["CD8+ T (cytotoxic)","CD8+ T (effector-memory)","CD8+ exhausted T"],
    "CD8_NK": ["CD8+ T (cytotoxic)","CD8+ T (effector-memory)","CD8+ exhausted T","NK cell"],
    "CD4":    ["CD4+ T (naive/central)","CD4+ T (memory)","Regulatory T (Treg)"],
}
SUB = {"0":"Proliferating T/NK","1":"CD8+ T (effector-memory)","7":"CD8+ T (effector-memory)",
    "23":"CD8+ T (effector-memory)","25":"CD8+ T (effector-memory)","5":"CD8+ T (cytotoxic)",
    "8":"CD8+ T (cytotoxic)","9":"CD8+ T (cytotoxic)","10":"CD8+ T (cytotoxic)","11":"CD8+ T (cytotoxic)",
    "13":"CD8+ T (cytotoxic)","19":"CD8+ T (cytotoxic)","15":"CD8+ exhausted T",
    "4":"CD4+ T (naive/central)","17":"CD4+ T (naive/central)","6":"CD4+ T (memory)","12":"CD4+ T (memory)",
    "18":"Regulatory T (Treg)","2":"NK cell","3":"NK cell","20":"NK cell","21":"NK cell","22":"NK cell",
    "24":"NK cell","14":"Unresolved (CD3-low)","16":"Unresolved (CD3-low)"}

tnk = ad.read_h5ad(BASE / "05_Outputs/annotation/tnk/tnk_subclustered.h5ad")
o = tnk.obs
o["tnk_subtype"] = o["leiden_tnk"].astype(str).map(SUB)
# attach tissue + patient (4 paired datasets only)
o["patient_uid"] = None; o["tissue_group"] = None
for ds, cfg in CONFIG.items():
    m = o["dataset"].astype(str).values == ds
    cores = [n[len(ds)+1:] for n in o.index[m]]
    norm = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r")
    pat = norm.obs[cfg["patient"]].astype(str).reindex(cores).values
    tis = norm.obs[cfg["tissue"]].astype(str).reindex(cores).map(cfg["map"]).values
    o.loc[m, "patient_uid"] = [f"{ds}|{p}" for p in pat]
    o.loc[m, "tissue_group"] = tis
    norm.file.close()

# compute per-cell signature scores from the m_ columns
for sig, (genes, _) in SIGS.items():
    cols = [f"m_{g}" for g in genes if f"m_{g}" in o.columns]
    o[f"score_{sig}"] = o[cols].astype(float).mean(axis=1, skipna=True)

def paired_test(sig, comp):
    sub = o[o["tnk_subtype"].isin(COMPART[comp]) & o["tissue_group"].notna()].copy()
    g = sub.groupby(["patient_uid","tissue_group"])
    sizes = g.size(); meanscore = g[f"score_{sig}"].mean()
    df = pd.DataFrame({"n": sizes, "score": meanscore}).reset_index()
    df = df[df["n"] >= MIN]
    paired = (df.groupby("patient_uid")["tissue_group"].nunique().pipe(lambda s: s[s==2]).index)
    tu = [df[(df.patient_uid==p)&(df.tissue_group=="Tumor")]["score"].values[0] for p in paired]
    no = [df[(df.patient_uid==p)&(df.tissue_group=="Normal")]["score"].values[0] for p in paired]
    tu, no = np.array(tu), np.array(no)
    stat, pv = ss.wilcoxon(tu, no) if (len(tu) >= 5 and not np.allclose(tu, no)) else (np.nan, np.nan)
    return paired, tu, no, pv

rows = []
for sig, (_, comp) in SIGS.items():
    paired, tu, no, pv = paired_test(sig, comp)
    rows.append({"signature": sig, "compartment": comp, "n_pairs": len(tu),
                 "mean_tumor": round(float(np.mean(tu)),3), "mean_normal": round(float(np.mean(no)),3),
                 "diff_T_minus_N": round(float(np.mean(tu-no)),3),
                 "direction": "up in tumor" if np.mean(tu-no)>0 else "down in tumor", "p_value": pv})
    # plot
    fig, ax = plt.subplots(figsize=(3.2,4))
    for a,b in zip(no,tu): ax.plot([0,1],[a,b],color="grey",alpha=0.5,lw=0.8,marker="o",ms=3)
    ax.boxplot([no,tu],positions=[0,1],widths=0.5,showfliers=False)
    ax.set_xticks([0,1]); ax.set_xticklabels(["Adjacent\nnormal","Tumor"]); ax.set_ylabel("mean score")
    ax.set_title(f"{sig} ({comp})",fontsize=9)
    if np.isfinite(pv): ax.text(0.5,0.97,f"p={pv:.1e}",ha="center",va="top",transform=ax.transAxes,fontsize=8)
    fig.tight_layout(); fig.savefig(OUT/"plots"/f"sig_{sig}.png",dpi=150); plt.close(fig)

res = pd.DataFrame(rows)
pv = res["p_value"].values; n=len(pv); order=np.argsort(pv)
adj=np.empty(n); ranked=pv[order]*n/np.arange(1,n+1); adj[order]=np.minimum.accumulate(ranked[::-1])[::-1]
res["p_adj_BH"]=np.clip(adj,0,1)
res.to_csv(OUT/"stage7b_signature_results.csv",index=False)
pd.set_option("display.width",200)
print("=== STAGE 7b — functional signatures, tumor vs adjacent-normal (paired) ===")
print(res.to_string(index=False))
print("\nSTAGE 7b DONE")
