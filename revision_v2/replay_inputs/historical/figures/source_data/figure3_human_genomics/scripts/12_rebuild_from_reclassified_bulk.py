#!/usr/bin/env python3
"""Rebuild Figure 3 from platform-appropriate bulk reclassification outputs."""
from __future__ import annotations

from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
OUT, PANELS = ROOT / "output", ROOT / "panels"
OUT.mkdir(exist_ok=True); PANELS.mkdir(exist_ok=True)
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":7.5, "axes.spines.top":False, "axes.spines.right":False, "pdf.fonttype":42, "svg.fonttype":"none"})

effects = pd.read_csv(PROJECT / "results/bulk_evidence/bulk_evidence_reclassified.csv")
summary = pd.read_csv(PROJECT / "results/bulk_evidence/bulk_gene_summary_reclassified.csv")
ranking = pd.read_csv(PROJECT / "results/target_scoring/primary_genomic_ranking.csv")
top = ranking.head(15)["gene"].tolist()
effects = effects[effects.gene.isin(top)].copy()
effects["gene"] = pd.Categorical(effects.gene, categories=top, ordered=True)
order = ["GSE102485", "GSE94019", "GSE60436", "GSE160306/GSE160310"]
short = ["FVM vs retina", "CD31+ endo", "active FVM", "DR retina"]
effects["dataset"] = pd.Categorical(effects.dataset, categories=order, ordered=True)

fig = plt.figure(figsize=(7.08, 7.55), constrained_layout=True)
grid = fig.add_gridspec(3, 3, height_ratios=[0.8, 2.1, 1.7], width_ratios=[1.05, 1.15, 1.15])
axA = fig.add_subplot(grid[0, :]); axB = fig.add_subplot(grid[1, 0]); axC = fig.add_subplot(grid[1, 1:]); axD = fig.add_subplot(grid[2, :2]); axE = fig.add_subplot(grid[2, 2])
fig.suptitle("Figure 3. Independent transcriptomic evidence across DR/PDR datasets", x=0.02, ha="left", fontsize=11, fontweight="bold")

# A. Design and model overview
axA.axis("off")
cards = [
    ("GSE102485", "20 FVM vs 3 retina\nedgeR QL"),
    ("GSE94019", "9 FVM endo vs 4 retina\nlimma-voom"),
    ("GSE60436", "3 active FVM vs retina\nGPL6884 limma"),
    ("GSE160306/GSE160310", "39 DR retina vs 20 controls\nsite-adjusted voom"),
]
for i,(name,desc) in enumerate(cards):
    x=.02+i*.245
    axA.text(x, .67, name, transform=axA.transAxes, fontsize=8.2, fontweight="bold", va="center", ha="left", color="#17365D")
    axA.text(x, .22, desc, transform=axA.transAxes, fontsize=6.4, va="center", ha="left", color="#374151")
    axA.plot([x-.005,x+.22],[.48,.48], transform=axA.transAxes, color="#B7C9D6", lw=1.3)
axA.text(-.01,.95,"A",transform=axA.transAxes,fontweight="bold",fontsize=11)

# B. top candidate heatmap with FDR marks
pivot = effects.pivot(index="gene", columns="dataset", values="log2FC").reindex(index=top, columns=order)
norm = TwoSlopeNorm(vmin=np.nanmin(pivot.values), vcenter=0, vmax=np.nanmax(pivot.values))
im=axB.imshow(pivot.values, aspect="auto", cmap="RdBu_r", norm=norm)
axB.set_xticks(range(4)); axB.set_xticklabels(short, rotation=45, ha="right", fontsize=6.6)
axB.set_yticks(range(len(top))); axB.set_yticklabels(top, fontsize=7)
axB.set_title("Dataset-specific log2FC", loc="left", fontsize=8.5, fontweight="bold")
for i,g in enumerate(top):
    for j,d in enumerate(order):
        row=effects[(effects.gene==g)&(effects.dataset==d)]
        if not row.empty and row.iloc[0].FDR<=.05: axB.text(j,i,"*",ha="center",va="center",fontsize=11,color="black")
cb=fig.colorbar(im,ax=axB,fraction=.046,pad=.02); cb.set_label("disease - reference",fontsize=6.5); cb.ax.tick_params(labelsize=6)
axB.text(-.25,1.05,"B",transform=axB.transAxes,fontweight="bold",fontsize=11)

# C. forest estimates for six representative candidates
rep = [g for g in ["COL5A1","FN1","CFH","SPARC","CTSB","CDH6"] if g in top]
cols = {"GSE102485":"#C4574D","GSE94019":"#3B82A0","GSE60436":"#8A6BBE","GSE160306/GSE160310":"#4F9D69"}
offsets=np.linspace(-.26,.26,4)
for ri,g in enumerate(rep):
    for j,d in enumerate(order):
        r=effects[(effects.gene==g)&(effects.dataset==d)].iloc[0]
        y=ri+offsets[j]
        if pd.notna(r.log2FC):
            if pd.notna(r.CI_lower): axC.plot([r.CI_lower,r.CI_upper],[y,y],color=cols[d],lw=1)
            axC.scatter(r.log2FC,y,color=cols[d],s=20,zorder=3,marker='o' if r.FDR<=.05 else 's')
axC.axvline(0,color="#6B7280",lw=.8); axC.set_yticks(range(len(rep))); axC.set_yticklabels(rep,fontsize=7.5); axC.invert_yaxis(); axC.set_xlabel("log2FC (disease - reference)",fontsize=7)
axC.set_title("Representative tissue-aware effect estimates",loc="left",fontsize=8.5,fontweight="bold")
axC.legend([plt.Line2D([0],[0],color=cols[d],marker='o',lw=1) for d in order],["GSE102485","GSE94019","GSE60436","GSE160306/10"],fontsize=6,loc="lower right",frameon=False,ncol=2)
axC.text(-.10,1.05,"C",transform=axC.transAxes,fontweight="bold",fontsize=11)

# D. categorical cross-dataset classification
tier_order=["FDR_supported_disease_associated_increase","nominally_supported_disease_associated_increase","directionally_concordant_non_significant","opposite_direction_or_nonpositive","unavailable_or_not_mapped"]
tier_label={tier_order[0]:"FDR",tier_order[1]:"nominal",tier_order[2]:"directional",tier_order[3]:"opposite",tier_order[4]:"unavailable"}
tier_color={tier_order[0]:"#2E8B57",tier_order[1]:"#78B985",tier_order[2]:"#B8D9BE",tier_order[3]:"#D88A7B",tier_order[4]:"#E5E7EB"}
for i,g in enumerate(top):
    for j,d in enumerate(order):
        r=effects[(effects.gene==g)&(effects.dataset==d)].iloc[0]
        axD.scatter(j,i,s=52,color=tier_color[r.support_tier],marker='s',edgecolor='white',lw=.5)
axD.set_xticks(range(4)); axD.set_xticklabels(short,rotation=35,ha='right',fontsize=6.7); axD.set_yticks(range(len(top))); axD.set_yticklabels(top,fontsize=7); axD.invert_yaxis(); axD.set_title("Support tier by comparison",loc="left",fontsize=8.5,fontweight="bold")
axD.text(-.12,1.04,"D",transform=axD.transAxes,fontweight="bold",fontsize=11)
legend=[plt.Line2D([0],[0],marker='s',color='w',markerfacecolor=tier_color[t],markersize=7,label=tier_label[t]) for t in tier_order]
axD.legend(handles=legend,fontsize=6,loc='lower left',ncol=3,frameon=False,bbox_to_anchor=(0,-.35))

# E. summary breadth per top candidate
s = summary.set_index("gene").reindex(top)
y=np.arange(len(top)); axE.barh(y,s.n_evaluable,color="#D9E2F3",label="evaluable"); axE.barh(y,s.n_positive_direction,color="#5D8CC0",label="up direction"); axE.barh(y,s.n_FDR_support,color="#1F5A9D",label="FDR support")
axE.set_yticks(y); axE.set_yticklabels(top,fontsize=7); axE.invert_yaxis(); axE.set_xlim(0,4.2); axE.set_xlabel("comparisons",fontsize=7); axE.set_title("Evidence breadth",loc="left",fontsize=8.5,fontweight="bold"); axE.legend(fontsize=5.8,frameon=False,loc="lower right")
axE.text(-.25,1.04,"E",transform=axE.transAxes,fontweight="bold",fontsize=11)

for fmt,dpi in [("png",300),("tiff",600),("svg",None),("pdf",None)]:
    path=OUT/f"Figure3_Human_Genomics.{fmt}"
    fig.savefig(path,dpi=dpi,bbox_inches="tight")
fig.savefig(OUT/"Figure3_Human_Genomics_600dpi.tiff",dpi=600,bbox_inches="tight")
plt.close(fig)

legend = """# Figure 3 legend\n\n**Figure 3. Independent transcriptomic evidence across DR/PDR datasets.** (A) Dataset-specific designs and platform-appropriate models. GSE102485 compares diabetic neovascular membranes with normal retina; GSE94019 compares PDR fibrovascular-membrane CD31+ cells with control retinal CD31+ cells; GSE60436 compares active fibrovascular membranes with retina; and GSE160306/GSE160310 compares NPDR/PDR retina with control retina while accounting for sample site and repeated donors where possible. (B) Disease-reference log2 fold changes for the top 15 primary-ranking candidates. Asterisks indicate FDR <= 0.05 within the full tested gene set of that dataset. (C) Representative tissue-aware effect estimates; circles denote FDR-supported observations and squares other evaluable observations. (D) Categorical support classifications. (E) Evidence breadth. These results describe external transcriptomic consistency across heterogeneous public resources, not matched-cohort validation or causal evidence.\n"""
(OUT/"figure3_legend_human_genomics.md").write_text(legend)
