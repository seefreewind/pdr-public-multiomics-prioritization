# Lowercase panel labels at plotting time; no numeric data or coordinates change.
import re as _re
from matplotlib.text import Text as _Text
_set_text_original = _Text.set_text
def _lower_panel_text(self, value):
    if isinstance(value, str):
        value = _re.sub(r'^([A-I])(?=\s|$)', lambda m: m[0].lower(), value)
    return _set_text_original(self, value)
_Text.set_text = _lower_panel_text
from pathlib import Path
import ast,sys,shutil,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
R=Path(__file__).resolve().parents[1];OLD=R/'replay_inputs/historical' if (R/'replay_inputs/historical').exists() else R.parent/'JAG_major_revision_20261114';O=R/'05_figures';O.mkdir(exist_ok=True)
code=(OLD/'figures/build_figures.py').read_text()
tree=ast.parse(code);tree.body=[n for n in tree.body if not isinstance(n,ast.If)]
ns={'__file__':str(R/'scripts/figures.py'),'__name__':'figure_functions'};saved=sys.argv;sys.argv=[sys.argv[0]]
exec(compile(ast.fix_missing_locations(tree),'<historical-figure-functions>','exec'),ns);sys.argv=saved
ns.update(OUT=O,SOURCE=OLD/'figures/source_data',ARCHIVE=OLD/'figures/source_data',DATA=O/'saved_data');ns['DATA'].mkdir(exist_ok=True)
original_read=ns['read']
def read(path):
 d=original_read(path)
 if path.endswith('target_priority_v7_retina_twas.csv'):
  fixed=pd.read_csv(OLD/'genetic_audit/source_data/results/ranking/primary_rank_average_ties.csv').gene
  d=d[d.gene.isin(fixed)].copy()
  d.to_csv(ns['DATA']/Path(path).name,index=False)
 return d
ns['read']=read
original_source=ns['source']
def source(n,filename):
 s=original_source(n,filename)
 if n==4:s=s.replace('d["rank"] = d["current_evidence_score_v7"].rank(ascending=False, method="min")','d["rank"] = d["gene"].map(dict(zip(pd.read_csv("'+str(OLD/'genetic_audit/source_data/results/ranking/primary_rank_average_ties.csv')+'\").gene, pd.read_csv("'+str(OLD/'genetic_audit/source_data/results/ranking/primary_rank_average_ties.csv')+'\").primary_genomic_rank)))')
 if n==5:s=s.replace('Gene-level rank uncertainty (selected top 20)','Rank sensitivity across evidence definitions').replace('legacy v7','historical score').replace('Legacy v7','Historical score')
 return s
ns['source']=source
# Update legend keys without changing P values, coordinates or model outputs.
f4=ast.get_source_segment(code,next(n for n in ast.parse(code).body if isinstance(n,ast.FunctionDef) and n.name=='figure4'))
f4=f4.replace('Legacy v7 rank','Primary consensus rank').replace('retaining the original legacy-v7 rank color','using the current primary consensus rank color within the fixed 430-gene set')
exec(f4,ns)
for name in ['figure2','figure3','figure4','figure5']:ns[name]()
for n in [2,3,4,5]:
 # Remove redundant in-image manuscript figure titles.
 pass
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none'})
fig,ax=plt.subplots(figsize=(15,10));ax.set(xlim=(0,15),ylim=(0,10));ax.axis('off')
def box(x,y,w,h,text,color):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.08',facecolor=color,edgecolor='#5a6368'));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=11)
def arrow(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=15,color='#555555',lw=1.2))
box(.4,8.4,5.3,1,'Retrospectively reconstructed eligibility\n398 scRNA seeds + 35 protein seeds - 3 overlaps\n430 fixed candidates','#e8edef')
box(7,8.4,7.2,1,'Primary evidence roles are distinct; sources are unpaired\nPDR lesion expression and broader DR genetic outcomes','#f2f2f2')
labels=[('PDR FVM scRNA-seq\nCell-type localization','#dbeef7'),('External bulk contrasts\nTissue-specific consistency','#e0f0e6'),('FinnGen R13\nLocus-level screening','#fae8d6'),('EyeGEx retina TWAS\nPredicted-expression association','#e7e2f3')]
for i,(text,c) in enumerate(labels):
 x=.4+i*3.6;box(x,6.3,3.2,1.25,text,c);arrow((3.05,8.4),(x+1.6,7.55));arrow((x+1.6,6.3),(7.5,4.6))
ax.text(11,5.8,'FinnGen and TWAS share GWAS outcomes',ha='center',fontsize=10,bbox={'facecolor':'white','edgecolor':'none','pad':3})
box(3.2,3.5,8.5,1.1,'Equal-weight Borda-style ranking\nMHC association inputs masked before informative ranking\nUnavailable / masked inputs: rank 215.5, contribution 215.5','#f1f3f4')
box(.4,1.65,6.4,1,'Secondary annotation only\nOcular proteins, pathways, OCTA context, druggability\nProtein-informed eligibility is disclosed separately','#faf2dc')
box(8,1.65,6.2,1,'Post hoc sensitivities\nMissing rules, MHC, family weights, global TWAS BH\nBulk hold-out, QC and doublet removal','#e7edef')
arrow((7.5,3.5),(3.6,2.65));arrow((7.5,3.5),(11.1,2.65))
box(3.5,.15,8,.8,'Hypothesis-generating candidates for future evaluation\nRanking stability does not establish biological or causal validity','#e5f0ea');arrow((3.6,1.65),(7.5,.95));arrow((11.1,1.65),(7.5,.95))
fig.savefig(O/'Figure1.png',dpi=300,bbox_inches='tight');fig.savefig(O/'Figure1.svg',bbox_inches='tight');plt.close(fig)
S1=R/'replay_inputs/round2' if (R/'replay_inputs/round2').exists() else R.parent/'JAG_round2_revision_20261209'
shutil.copy2(R/'figures/Figure_S1_V2.png',O/'Figure_S1.png');shutil.copy2(R/'figures/Figure_S1_V2.svg',O/'Figure_S1.svg')
def export(fig,name):
 fig.savefig(O/(name+'.png'),dpi=260,bbox_inches='tight');fig.savefig(O/(name+'.svg'),bbox_inches='tight');plt.close(fig)
fam=pd.read_csv(R/'04_sensitivity_analysis/FAMILY_BALANCED_RANKING.tsv',sep='\t');corr=pd.read_csv(R/'04_sensitivity_analysis/EVIDENCE_LAYER_CORRELATION.tsv',sep='\t')
fig,axs=plt.subplots(1,2,figsize=(13,5),layout='constrained');labs=['scrna','bulk','finngen','twas'];mat=np.eye(4)
for r in corr[corr.scope.eq('all_candidates_midpoint')].itertuples():i=labs.index(r.layer_a);j=labs.index(r.layer_b);mat[i,j]=mat[j,i]=r.rho
im=axs[0].imshow(mat,vmin=-1,vmax=1,cmap='RdBu_r');axs[0].set(xticks=range(4),xticklabels=labs,yticks=range(4),yticklabels=labs,title='A  Layer rank correlation (430 candidates)')
for i in range(4):
 for j in range(4):axs[0].text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center')
fig.colorbar(im,ax=axs[0],label='Spearman rho');axs[1].scatter(fam.primary_rank,fam.family_balanced_rank,s=9,c='#287a8b');axs[1].plot([1,430],[1,430],ls='--',c='gray');axs[1].set(xlabel='Primary consensus rank',ylabel='Family-balanced rank',title='B  Fixed family-balanced weights')
export(fig,'Figure_S2')
tw=pd.read_csv(R/'04_sensitivity_analysis/TWAS_GLOBAL_BH_SENSITIVITY.tsv',sep='\t');v=tw[tw.valid].copy();fig,ax=plt.subplots(figsize=(7,6),layout='constrained')
for flag,c,label in [(False,'#287a8b','Non-MHC'),(True,'#b66b3d','MHC flagged')]:
 d=v[v.mhc_caution_flag.eq(flag)];ax.scatter(-np.log10(d.endpoint_FDR_replay),-np.log10(d.global_FDR),s=16,c=c,alpha=.6,label=label)
ax.axhline(-np.log10(.05),ls=':',c='gray');ax.axvline(-np.log10(.05),ls=':',c='gray');ax.set(xlabel='Endpoint-specific -log10(FDR)',ylabel='Global -log10(FDR)',title='Post hoc cross-endpoint multiplicity sensitivity');ax.legend();export(fig,'Figure_S3')
h=pd.read_csv(R/'04_sensitivity_analysis/HELDOUT_PERFORMANCE_REPLAY.tsv',sep='\t');h=h[h.status.eq('EVALUABLE')];fig,axs=plt.subplots(1,3,figsize=(15,5),layout='constrained')
for ax,metric in zip(axs,['AUROC','average_precision','top30_positive']):
 for i,(method,c) in enumerate([('consensus','#287a8b'),('scrna_only','#c47744')]):
  d=h[h.method.eq(method)];ax.bar(np.arange(len(d))+(i-.5)*.34,d[metric],width=.34,color=c,label=method)
 ax.set(xticks=range(3),xticklabels=h[h.method.eq('consensus')].dataset, title=metric);ax.tick_params(axis='x',rotation=25);ax.legend()
export(fig,'Figure_S4')
g=pd.read_csv(R/'02_statistical_audit/GSE60436_MODERATED_STATISTICS.tsv',sep='\t');e=pd.read_csv(R/'02_statistical_audit/GSE60436_COL5A1_EXPRESSION.tsv',sep='\t');fig,axs=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
axs[0].scatter(e.role,e.log2_averaged_expression,c=['#287a8b' if r=='control' else '#c47744' for r in e.role]);axs[0].set(title='A  COL5A1 sample expression',ylabel='Log2 intensity (probe-averaged)')
axs[1].hist(np.log10(g.df_total),bins=40,color='#287a8b');axs[1].set(title='B  Moderated degrees of freedom',xlabel='log10(df.total)',ylabel='Genes')
axs[2].scatter(np.abs(g.moderated_t),-np.log10(g.P.clip(lower=1e-300)),s=2,alpha=.3,color='#287a8b');axs[2].set(title='C  Reconstructed moderated statistics',xlabel='Absolute moderated t',ylabel='-log10(P)');export(fig,'Figure_S5')
ds=pd.read_csv(R/'04_sensitivity_analysis/DOUBLET_REMOVAL_RANK_SENSITIVITY.tsv',sep='\t');ss=pd.read_csv(R/'02_statistical_audit/SCRUBLET_AUDIT.tsv',sep='\t');fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained')
axs[0].bar(ss.sample_id,ss.detected_fraction*100,color='#287a8b');axs[0].tick_params(axis='x',rotation=65);axs[0].set(title='A  Scrublet detected fraction',ylabel='Flagged cells (%)')
p=ds.pivot(index='gene',columns='scenario',values='consensus_rank');axs[1].scatter(p.raw_reconstructed_reference,p.remove_85_flagged,s=8,color='#287a8b');axs[1].plot([1,430],[1,430],ls='--',c='gray');axs[1].set(title='B  Fixed-cluster doublet-removal sensitivity',xlabel='Raw-union reference consensus rank',ylabel='After removal of flagged cells');export(fig,'Figure_S6')
(O/'figure_legends_from_builder.md').write_text('\n\n'.join(ns['legends']))
print(json.dumps(ns['checks'],indent=2))
