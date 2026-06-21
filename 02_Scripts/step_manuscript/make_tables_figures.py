#!/usr/bin/env python
"""Render manuscript Tables as PNGs and assemble Figures from existing outputs + new plots."""
import glob, shutil, numpy as np, pandas as pd
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.image as mpimg

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
DS = BASE / "05_Outputs/downstream"; ANN = BASE / "05_Outputs/annotation"
M = BASE / "05_Outputs/manuscript"; (M/"tables").mkdir(parents=True, exist_ok=True); (M/"figures").mkdir(parents=True, exist_ok=True)

def table_png(df, path, title, fontsize=8, colw=None):
    fig, ax = plt.subplots(figsize=(min(2+1.4*len(df.columns),14), 0.5+0.32*len(df)))
    ax.axis("off"); ax.set_title(title, fontweight="bold", fontsize=fontsize+2, loc="left", pad=10)
    t = ax.table(cellText=df.values, colLabels=df.columns, loc="center", cellLoc="center")
    t.auto_set_font_size(False); t.set_fontsize(fontsize); t.scale(1, 1.3)
    for (r,c),cell in t.get_celld().items():
        if r==0: cell.set_facecolor("#34495e"); cell.set_text_props(color="white", fontweight="bold")
        elif r%2==0: cell.set_facecolor("#f2f4f5")
    fig.tight_layout(); fig.savefig(path, dpi=200, bbox_inches="tight"); plt.close(fig); print("wrote", path.name)

# --- Table 1: datasets ---
t1 = pd.DataFrame([
 ["GSE112271","Losic et al. 2020","Nat Commun","10x","HBV-HCC","32,318"],
 ["GSE140228","Zhang et al. 2019","Cell","10x/SS2","HBV-HCC","40,568"],
 ["GSE149614","Lu et al. 2022","Nat Commun","10x","HBV-HCC","24,820"],
 ["GSE151530","Ma et al. 2021","J Hepatol","10x","HBV-HCC","13,047"],
 ["GSE156625","Sharma et al. 2020","Cell","10x","HBV-HCC","36,259"],
 ["GSE282701","Liu et al. 2025","Mol Clin Oncol","SeekOne","HBV-HCC","49,321"],
 ["GSE124395","Aizarani et al. 2019","Nature","mCEL-Seq2","Healthy","11,311"],
 ["GSE136103","Ramachandran et al. 2019","Nature","10x","Healthy","32,166"],
 ["GSE129933*","Tamburini et al. 2019","Front Immunol","10x","Healthy (val.)","360"],
], columns=["Accession","Source study","Journal","Platform","Etiology","Cells (QC+)"])
table_png(t1, M/"tables"/"Table1_datasets.png", "Table 1. Datasets in the integrated HBV-HCC liver atlas  (*held-out validation)")

# --- Table 2: paired DA ---
try:
    da = pd.read_csv(DS/"stage7a_paired_DA_results.csv")
    da = da[["cell_type","median_tumor_pct","median_normal_pct","direction","p_value","p_adj_BH"]].copy()
    da["p_value"]=da["p_value"].map(lambda x:f"{x:.1e}" if pd.notna(x) else "")
    da["p_adj_BH"]=da["p_adj_BH"].map(lambda x:f"{x:.3f}" if pd.notna(x) else "")
    da.columns=["Cell type","Tumor %","Normal %","Direction","p (Wilcoxon)","FDR"]
    table_png(da, M/"tables"/"Table2_paired_DA.png", "Table 2. Paired differential abundance: HBV-HCC tumour vs adjacent-normal (n=18)", fontsize=7)
except Exception as e: print("T2 fail", e)

# --- Table 3: TCGA survival ---
try:
    sv = pd.read_csv(DS/"tcga/tcga_survival_results.csv")
    sv.columns=["Score/gene","HR per SD","p (Cox)","HR high vs low","p (log-rank)","FDR (Cox)"]
    table_png(sv, M/"tables"/"Table3_TCGA_survival.png", "Table 3. TCGA-LIHC overall-survival associations (n=365, 129 deaths)", fontsize=7)
except Exception as e: print("T3 fail", e)

# --- Fig 2: montage of paired DA boxplots ---
try:
    pics = sorted(glob.glob(str(DS/"plots/paired_*.png")))
    if pics:
        n=len(pics); cols=3; rows=int(np.ceil(n/cols))
        fig,axes=plt.subplots(rows,cols,figsize=(cols*3.0,rows*3.6))
        for ax,p in zip(np.atleast_1d(axes).ravel(), pics):
            ax.imshow(mpimg.imread(p)); ax.axis("off")
        for ax in np.atleast_1d(axes).ravel()[len(pics):]: ax.axis("off")
        fig.suptitle("Figure 2. Paired tumour vs adjacent-normal abundance (HBV-HCC, n=18)", fontweight="bold")
        fig.tight_layout(); fig.savefig(M/"figures"/"Fig2_paired_DA.png", dpi=150, bbox_inches="tight"); plt.close(fig); print("wrote Fig2")
except Exception as e: print("Fig2 fail", e)

# --- Fig 4: CellChat top differential pathways ---
try:
    pw = pd.read_csv(DS/"cellchat/pathway_strength_by_condition.csv")
    piv = pw.pivot_table(index="name", columns="group", values="contribution", aggfunc="first").fillna(0)
    piv["diff"]=piv.get("Tumor",0)-piv.get("Normal",0)
    top = pd.concat([piv.sort_values("diff").head(8), piv.sort_values("diff").tail(8)])
    fig,ax=plt.subplots(figsize=(7,6)); y=np.arange(len(top))
    ax.barh(y-0.2, top.get("Normal",0), 0.4, label="Adjacent-normal", color="steelblue")
    ax.barh(y+0.2, top.get("Tumor",0), 0.4, label="Tumour", color="firebrick")
    ax.set_yticks(y); ax.set_yticklabels(top.index, fontsize=8); ax.set_xlabel("Signaling strength (contribution)")
    ax.legend(); ax.set_title("Figure 4. CellChat pathway strength, tumour vs adjacent-normal", fontweight="bold", fontsize=10)
    fig.tight_layout(); fig.savefig(M/"figures"/"Fig4_cellchat_pathways.png", dpi=150, bbox_inches="tight"); plt.close(fig); print("wrote Fig4")
except Exception as e: print("Fig4 fail", e)

# --- Fig 5a: DEG volcano ---
try:
    deg=pd.read_csv(DS/"deg/deg_tumor_vs_normal.csv")
    fig,ax=plt.subplots(figsize=(6,5))
    sig=deg["FDR"]<0.05
    ax.scatter(deg.loc[~sig,"logFC"], -np.log10(deg.loc[~sig,"FDR"]), s=3, color="lightgrey")
    ax.scatter(deg.loc[sig,"logFC"], -np.log10(deg.loc[sig,"FDR"]), s=3, color="firebrick", alpha=.5)
    for g in ["FOXP3","TREM2","SPP1","CTLA4","CLEC4G","STAB2"]:
        r=deg[deg["gene"]==g]
        if len(r): ax.annotate(g,(r["logFC"].values[0],-np.log10(r["FDR"].values[0])),fontsize=8,fontweight="bold")
    ax.set_xlabel("log2FC (tumour vs normal)"); ax.set_ylabel("-log10 FDR")
    ax.set_title("Figure 5a. Pseudobulk DEG (paired)", fontweight="bold", fontsize=10)
    fig.tight_layout(); fig.savefig(M/"figures"/"Fig5a_DEG_volcano.png", dpi=150, bbox_inches="tight"); plt.close(fig); print("wrote Fig5a")
except Exception as e: print("Fig5a fail", e)

# --- copy existing figures with manuscript names ---
copies = {
 ANN/"plots/umap_celltype.png": M/"figures"/"Fig1_atlas_umap_celltype.png",
 ANN/"tnk/plots/umap_tnk_subtype.png": M/"figures"/"Fig3_tnk_subtypes.png",
 DS/"tcga/plots/km_SPP1.png": M/"figures"/"Fig5b_TCGA_KM_SPP1.png",
 ANN/"plots/matrixplot_qc_marker_heatmap.png": M/"figures"/"FigS2_marker_heatmap.png",
}
for src,dst in copies.items():
    if src.exists(): shutil.copy(src,dst); print("copied", dst.name)
    else: print("missing", src.name)
print("DONE tables+figures")
