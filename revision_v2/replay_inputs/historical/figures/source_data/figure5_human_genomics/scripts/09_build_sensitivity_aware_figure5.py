#!/usr/bin/env python3
"""Build Figure 5 as sensitivity to evidence definitions, not robustness."""
from __future__ import annotations

from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent
OUT = ROOT / "output"
OUT.mkdir(exist_ok=True)
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":7.2,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none"})

rank = pd.read_csv(PROJECT / "results/ranking/primary_rank_average_ties.csv")
comparison = pd.read_csv(PROJECT / "results/ranking/missing_rule_comparison.csv")
loo = pd.read_csv(PROJECT / "results/ranking/layer_removal_sensitivity_average_ties.csv")
uncertainty = pd.read_csv(PROJECT / "results/ranking/gene_rank_uncertainty.csv")
v7 = pd.read_csv(PROJECT / "results/target_scoring/target_priority_v7_retina_twas.csv").set_index("gene")
rank = rank.sort_values(["primary_genomic_rank","gene"])
top = rank.head(12).copy()

fig = plt.figure(figsize=(8.1,7.65),constrained_layout=True)
gs = fig.add_gridspec(3,3,height_ratios=[1.2,1.2,1.1],width_ratios=[1.0,1.05,1.0])
axs=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[0,2]),fig.add_subplot(gs[1,:2]),fig.add_subplot(gs[1,2]),fig.add_subplot(gs[2,:])]
fig.suptitle("Figure 5. Candidate-gene prioritization and sensitivity to evidence definitions",x=.01,ha="left",fontsize=10.5,fontweight="bold")

# A selected neutral-rank primary ordering
p=top.iloc[::-1]
axs[0].hlines(range(len(p)),0,p.primary_genomic_score,color="#D7E2EA",lw=1)
axs[0].scatter(p.primary_genomic_score,range(len(p)),c="#356A9A",s=22)
axs[0].set_yticks(range(len(p)),p.gene,fontsize=6.5);axs[0].set_xlabel("neutral-rule Borda-style score");axs[0].set_title("A  Selected primary ranking",loc="left",fontweight="bold")

# B availability/evidence layer ranks
mat=np.c_[top.scrna_available.astype(int),top.bulk_available.astype(int),top.finngen_available.astype(int),top.twas_available.astype(int)]
axs[1].imshow(mat,aspect="auto",cmap=mpl.colors.ListedColormap(["#F1F3F5","#4387AC"]),vmin=0,vmax=1)
axs[1].set_xticks(range(4),["scRNA","bulk","FinnGen","TWAS"],rotation=35,ha="right",fontsize=6.4);axs[1].set_yticks(range(len(top)),top.gene,fontsize=6.3);axs[1].set_title("B  Primary-layer availability",loc="left",fontweight="bold")

# C secondary annotation only
sec=np.c_[v7.reindex(top.gene).proteomics_score_v1.fillna(0).gt(0),v7.reindex(top.gene).mechanism_score_v2.fillna(0).gt(0),v7.reindex(top.gene).octa_informed_score_v3.fillna(0).gt(0),v7.reindex(top.gene).druggability_score_v4.fillna(0).gt(0)].astype(int)
axs[2].imshow(sec,aspect="auto",cmap=mpl.colors.ListedColormap(["#F3F4F6","#D6C5A7"]),vmin=0,vmax=1)
axs[2].set_xticks(range(4),["protein","program","OCTA\ncontext","drug"],rotation=35,ha="right",fontsize=6.2);axs[2].set_yticks(range(len(top)),[]);axs[2].set_title("C  Secondary annotations",loc="left",fontweight="bold")

# D all alternative ranks against selected primary
d=rank.set_index("gene")
cols=["bottom_rank","neutral_rank","available_normalized_rank_min2"]
labels=["bottom-rank","neutral selected","available-layer normalized"]
colors=["#8DA0AE","#356A9A","#C9825E"]
for c,l,col in zip(cols,labels,colors): axs[3].scatter(d.primary_genomic_rank,d[c],s=7,alpha=.55,label=l,color=col)
v7_rank=v7.reindex(d.index).current_evidence_score_v7.rank(ascending=False,method="average")
axs[3].scatter(d.primary_genomic_rank,v7_rank,s=6,alpha=.35,label="legacy v7",color="#7A5C96")
axs[3].plot([1,430],[1,430],"--",lw=.7,color="#9CA3AF");axs[3].set_xlim(0,200);axs[3].set_ylim(200,0);axs[3].set_xlabel("selected neutral-rule rank");axs[3].set_ylabel("alternative rank");axs[3].legend(frameon=False,fontsize=6);axs[3].set_title("D  Missing-evidence rule comparison",loc="left",fontweight="bold")

# E leave-one-layer-out top 30 overlap
e=loo[loo.top_n.eq(30)].copy();axs[4].barh(range(len(e)),e.top_n_overlap,color="#6799C2");axs[4].set_yticks(range(len(e)),e.removed_layer,fontsize=6.5);axs[4].set_xlim(0,30);axs[4].set_xlabel("top-30 overlap");axs[4].set_title("E  Layer removal",loc="left",fontweight="bold")
for i,v in enumerate(e.top_n_overlap):axs[4].text(v+.35,i,str(v),va="center",fontsize=6.5)

# F rank uncertainty in the selected top 20, limited to preserve legible labels.
u=uncertainty.merge(d[["primary_genomic_rank"]],left_on="gene",right_index=True).sort_values("primary_genomic_rank").head(20).iloc[::-1]
axs[5].hlines(range(len(u)),u.rank_min,u.rank_max,color="#C9D7E2",lw=1.5);axs[5].scatter(u.primary_genomic_rank,range(len(u)),c="#356A9A",s=15,label="selected rank")
axs[5].set_yticks(range(len(u)),u.gene,fontsize=6.5);axs[5].set_xlabel("rank range across evidence definitions");axs[5].set_title("F  Gene-level rank uncertainty (selected top 20)",loc="left",fontweight="bold");axs[5].legend(frameon=False,fontsize=6,loc="lower right")

for fmt,dpi in [("png",300),("tiff",600),("svg",None),("pdf",None)]:fig.savefig(OUT/f"updated_Figure5.{fmt}",dpi=dpi,bbox_inches="tight")
fig.savefig(OUT/"updated_Figure5_600dpi.tiff",dpi=600,bbox_inches="tight")
for suffix in ["png","tiff","svg","pdf"]: fig.savefig(OUT/f"Figure5_Human_Genomics.{suffix}",dpi=600 if suffix=="tiff" else 300 if suffix=="png" else None,bbox_inches="tight")
plt.close(fig)

legend = """# Figure 5 legend

**Figure 5. Candidate-gene prioritization and sensitivity to evidence definitions.** (A) The selected primary ordering uses average ranks for exact layer-level ties and a neutral-rank rule for unavailable FinnGen or EyeGEx TWAS evidence. The score is an unweighted Borda-style consensus across scRNA lesion-context localization, external bulk transcriptomic evidence, FinnGen nearest-gene locus screening and candidate-level EyeGEx retinal TWAS. It is not a probability, effect size or causal confidence measure. (B) Availability of each primary layer for the leading candidates. (C) Ocular protein, curated biological-program, OCTA-informed context and druggability information are secondary annotations and do not contribute to the primary score. (D) Rank comparison under alternative missing-evidence rules. (E) Top-30 overlap after removal of each primary layer. (F) Rank range across evidence-definition scenarios for the selected top 20 candidates. The figure demonstrates sensitivity to evidence definitions; it does not establish a uniquely determined ordering, causal genes or patient-level imaging-omics relationships.
"""
(OUT / "figure5_legend_human_genomics.md").write_text(legend)
