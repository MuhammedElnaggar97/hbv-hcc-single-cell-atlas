#!/usr/bin/env python
"""Assemble labelled multi-panel figure composites (A/B/C) for the manuscript."""
import glob, numpy as np, pandas as pd
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.image as mpimg

BASE = Path("/Users/muhammedelnaggar/Desktop/Master's/Master's edits file ")
ANN = BASE/"05_Outputs/annotation"; DS = BASE/"05_Outputs/downstream"; M = BASE/"05_Outputs/manuscript/figures"

def panel(specs, out, title, ncols=None, figw=None, rowh=4.2):
    """specs = list of (image_path, label). Lays out in a grid with bold panel letters."""
    specs = [(p,l) for p,l in specs if Path(p).exists()]
    if not specs: print("skip", out, "(no panels)"); return
    n=len(specs); ncols=ncols or min(n,2); rows=int(np.ceil(n/ncols))
    fig,axes=plt.subplots(rows,ncols,figsize=(figw or ncols*5.2, rows*rowh))
    axes=np.atleast_1d(axes).ravel()
    for ax,(p,l) in zip(axes,specs):
        ax.imshow(mpimg.imread(str(p))); ax.axis("off")
        ax.text(-0.02,1.02,l,transform=ax.transAxes,fontsize=18,fontweight="bold",va="bottom",ha="right")
    for ax in axes[len(specs):]: ax.axis("off")
    if title: fig.suptitle(title, fontweight="bold", fontsize=13, y=0.995)
    fig.tight_layout(rect=[0,0,1,0.97]); fig.savefig(M/out, dpi=160, bbox_inches="tight"); plt.close(fig); print("wrote", out)

# Figure 1 — atlas
panel([(ANN/"plots/umap_celltype.png","A"), (ANN/"plots/dotplot_celltype_markers.png","B")],
      "Fig1_atlas.png", "Figure 1. Integrated HBV-HCC liver atlas: (A) cell-type UMAP, (B) canonical-marker dotplot", ncols=2)

# Figure 2 — paired DA boxplots A-F
pics = sorted(glob.glob(str(DS/"plots/paired_*.png")))
panel([(p, chr(65+i)) for i,p in enumerate(pics)],
      "Fig2_paired_DA.png", "Figure 2. Paired tumour vs adjacent-normal abundance (HBV-HCC, n=18)", ncols=3, rowh=3.8)

# Figure 3 — T/NK subtypes + signatures
sig = sorted(glob.glob(str(DS/"plots/sig_*.png")))
specs3 = [(ANN/"tnk/plots/umap_tnk_subtype.png","A"), (ANN/"tnk/plots/dotplot_tnk_markers.png","B")]
specs3 += [(p, chr(67+i)) for i,p in enumerate(sig)]
panel(specs3, "Fig3_tnk_subtypes.png",
      "Figure 3. T/NK subtypes (A UMAP, B markers) and functional-state shifts (C+ signatures)", ncols=3, rowh=3.8)

# Figure 4 — CellChat: A pathway strengths, B interaction counts
try:
    ci = pd.read_csv(DS/"cellchat/compare_interactions.csv")
    fig,ax=plt.subplots(figsize=(4,4)); x=np.arange(len(ci))
    ax.bar(x-0.2, ci["n_interactions"], 0.4, label="# interactions", color="slategray")
    ax2=ax.twinx(); ax2.bar(x+0.2, ci["total_strength"], 0.4, label="total strength", color="darkorange")
    ax.set_xticks(x); ax.set_xticklabels(ci["condition"]); ax.set_ylabel("# interactions"); ax2.set_ylabel("total strength")
    ax.set_title("Interaction summary", fontsize=10); fig.tight_layout()
    fig.savefig(M/"_fig4b_counts.png", dpi=150, bbox_inches="tight"); plt.close(fig)
except Exception as e: print("4b fail", e)
panel([(M/"Fig4_cellchat_pathways.png","A"), (M/"_fig4b_counts.png","B")],
      "Fig4_cellchat.png", "Figure 4. Cell-cell communication, tumour vs adjacent-normal (CellChat)", ncols=2)

# Figure 5 — DEG volcano + TCGA KM
panel([(M/"Fig5a_DEG_volcano.png","A"), (M/"Fig5b_TCGA_KM_SPP1.png","B")],
      "Fig5_DEG_TCGA.png", "Figure 5. (A) Pseudobulk DEG tumour vs normal; (B) TCGA-LIHC survival by SPP1", ncols=2)

print("DONE figure panels")
