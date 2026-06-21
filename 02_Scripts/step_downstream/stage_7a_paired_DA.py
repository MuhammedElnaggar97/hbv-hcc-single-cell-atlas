#!/usr/bin/env python
"""
Stage 7a — Differential abundance: HBV-HCC TUMOR vs ADJACENT-NORMAL liver, PAIRED within patient.

Core thesis test (new design, no re-integration). For each HBV patient who has BOTH tumor and
adjacent non-tumor tissue, compute the proportion of every cell type in each tissue, then test
tumor-vs-normal with a paired Wilcoxon signed-rank test (BH-FDR across cell types).

Uses the 4 datasets that carry paired tumor/adjacent-normal labels:
  GSE140228 (Donor / Tissue), GSE149614 (patient / site),
  GSE156625 (patientno / NormalvsTumor), GSE282701 (patient_id / tissue Para-tumor=Normal).
GSE112271 (tumor-only) and GSE151530 (no tissue label) are excluded from the paired test.

Outputs (05_Outputs/downstream/):
  stage7a_per_patient_proportions.csv   patient x tissue x cell type %
  stage7a_paired_DA_results.csv         per cell type: n_pairs, median tumor/normal %, diff, p, FDR
  plots/paired_<celltype>.png           paired tumor-vs-normal boxplots for key immune types
"""
import numpy as np, pandas as pd, scipy.stats as ss, anndata as ad
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

np.random.seed(42)
BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
NORM = BASE / "05_Outputs/normalized"
OUT = BASE / "05_Outputs/downstream"; (OUT / "plots").mkdir(parents=True, exist_ok=True)
MIN_CELLS = 50          # per patient x tissue, to make a proportion trustworthy

CONFIG = {
    "GSE140228": {"patient": "Donor",     "tissue": "Tissue",        "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE149614": {"patient": "patient",   "tissue": "site",          "map": {"Tumor": "Tumor", "Normal": "Normal"}},
    "GSE156625": {"patient": "patientno", "tissue": "NormalvsTumor", "map": {"T": "Tumor", "N": "Normal"}},
    "GSE282701": {"patient": "patient_id","tissue": "tissue",        "map": {"Tumor": "Tumor", "Para-tumor": "Normal"}},
}

# 1. atlas obs (cell_type_fine + dataset + barcodes)
atlas = ad.read_h5ad(BASE / "05_Outputs/annotation/atlas_annotated_v2.h5ad", backed="r")
meta = atlas.obs[["dataset", "cell_type_fine"]].copy()
meta["name"] = atlas.obs_names
atlas.file.close()
meta["patient_uid"] = None; meta["tissue_group"] = None

# 2. attach patient + tissue per dataset (strip 'GSE..._' prefix to match normalized barcodes)
for ds, cfg in CONFIG.items():
    m = meta["dataset"].astype(str).values == ds
    names = meta["name"].values[m]
    cores = [n[len(ds) + 1:] for n in names]
    norm = ad.read_h5ad(NORM / f"{ds}_metadata_fixed.h5ad", backed="r")
    o = norm.obs
    pat = o[cfg["patient"]].astype(str).reindex(cores).values
    tis = o[cfg["tissue"]].astype(str).reindex(cores).map(cfg["map"]).values
    meta.loc[m, "patient_uid"] = [f"{ds}|{p}" for p in pat]
    meta.loc[m, "tissue_group"] = tis
    norm.file.close()
    print(f"{ds}: {m.sum()} cells | tissue kept (Tumor/Normal): {pd.Series(tis).notna().sum()}")

# 3. keep only the 4 paired datasets and Tumor/Normal cells
d = meta.dropna(subset=["tissue_group"]).copy()
print(f"\ncells in paired tumor/normal analysis: {len(d):,}")
print("tissue:", d["tissue_group"].value_counts().to_dict())

# 4. per patient x tissue proportions of each cell type
grp = d.groupby(["patient_uid", "tissue_group"])
sizes = grp.size().rename("n").reset_index()
prop = (grp["cell_type_fine"].value_counts(normalize=True).mul(100).rename("pct").reset_index())
prop.to_csv(OUT / "stage7a_per_patient_proportions.csv", index=False)

# patient x tissue cell counts -> which patient/tissue pass MIN_CELLS
ok = sizes[sizes["n"] >= MIN_CELLS]
paired_patients = (ok.groupby("patient_uid")["tissue_group"].nunique()
                   .pipe(lambda s: s[s == 2]).index.tolist())
print(f"\npatients with BOTH tumor & normal (>= {MIN_CELLS} cells each): {len(paired_patients)}")
for p in paired_patients: print("  ", p)

# 5. paired Wilcoxon per cell type across paired patients
wide = prop.pivot_table(index=["patient_uid", "tissue_group"], columns="cell_type_fine",
                        values="pct", fill_value=0.0)
cell_types = list(wide.columns)
rows = []
for ct in cell_types:
    tu, no = [], []
    for p in paired_patients:
        try:
            tu.append(wide.loc[(p, "Tumor"), ct]); no.append(wide.loc[(p, "Normal"), ct])
        except KeyError:
            pass
    tu, no = np.array(tu), np.array(no)
    if len(tu) < 5 or np.allclose(tu, no):
        p_val = np.nan; stat = np.nan
    else:
        stat, p_val = ss.wilcoxon(tu, no, zero_method="wilcox")
    rows.append({"cell_type": ct, "n_pairs": len(tu),
                 "median_tumor_pct": round(float(np.median(tu)), 2),
                 "median_normal_pct": round(float(np.median(no)), 2),
                 "median_diff_T_minus_N": round(float(np.median(tu - no)), 2),
                 "direction": "up in tumor" if np.median(tu - no) > 0 else "down in tumor",
                 "p_value": p_val})
res = pd.DataFrame(rows)
# BH-FDR over tested cell types
mask = res["p_value"].notna()
p = res.loc[mask, "p_value"].values; n = len(p); order = np.argsort(p)
adj = np.empty(n); ranked = p[order] * n / np.arange(1, n + 1)
adj[order] = np.minimum.accumulate(ranked[::-1])[::-1]
res.loc[mask, "p_adj_BH"] = np.clip(adj, 0, 1)
res = res.sort_values("p_value")
res.to_csv(OUT / "stage7a_paired_DA_results.csv", index=False)
pd.set_option("display.width", 200)
print("\n=== PAIRED DA: tumor vs adjacent-normal (HBV patients) ===")
print(res.to_string(index=False))

# 6. paired boxplots for the immunosuppression-relevant types
KEY = ["Regulatory T (Treg)", "CD8+ exhausted T", "NK cell", "Macrophage (TAM)",
       "CD8+ T (cytotoxic)", "Kupffer cell"]
for ct in [k for k in KEY if k in cell_types]:
    tu = [wide.loc[(p, "Tumor"), ct] for p in paired_patients if (p, "Tumor") in wide.index and (p, "Normal") in wide.index]
    no = [wide.loc[(p, "Normal"), ct] for p in paired_patients if (p, "Tumor") in wide.index and (p, "Normal") in wide.index]
    fig, ax = plt.subplots(figsize=(3.2, 4))
    for a, b in zip(no, tu): ax.plot([0, 1], [a, b], color="grey", alpha=0.5, lw=0.8, marker="o", ms=3)
    ax.boxplot([no, tu], positions=[0, 1], widths=0.5, showfliers=False)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Adjacent\nnormal", "Tumor"])
    ax.set_ylabel("% of cells"); ax.set_title(ct, fontsize=9)
    pv = res.loc[res.cell_type == ct, "p_value"].values
    if len(pv) and np.isfinite(pv[0]): ax.text(0.5, 0.97, f"p={pv[0]:.1e}", ha="center", va="top", transform=ax.transAxes, fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "plots" / f"paired_{ct.split('(')[0].strip().replace(' ','_').replace('+','')}.png", dpi=150); plt.close(fig)

print("\nSTAGE 7a DONE — results: stage7a_paired_DA_results.csv | n paired patients:", len(paired_patients))
