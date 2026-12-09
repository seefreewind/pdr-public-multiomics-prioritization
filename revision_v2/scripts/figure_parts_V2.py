from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]
W=R.parent
a=pd.read_csv(R/'replay_inputs/cluster_V2/archived_16466_cell_qc_annotations.tsv.gz',sep='\t')
a['original_cluster']=a.leiden_harmony_r0_8.astype(int)
fra=pd.read_csv(R/'analysis/cluster_V2/cluster_sample_fractions.csv',index_col=0)
datasets=pd.read_csv(R/'analysis/cluster_V2/cluster_dataset_fractions.csv',index_col=0)
metrics=pd.read_csv(R/'analysis/cluster_V2/partition_comparison_verified.csv')
matches=pd.read_csv(R/'analysis/cluster_V2/cluster_correspondence_verified.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'svg.fonttype':'none','axes.titlesize':15,'axes.labelsize':13})
def make(n):return plt.subplots(n,1,figsize=(9,10.6 if n==2 else 5),layout='constrained')
def save(fig,name):
    fig.savefig(R/'figures'/f'{name}.png',dpi=260);fig.savefig(R/'figures'/f'{name}.svg');plt.close(fig)
def heat(fig,ax,data,title,label):
    im=ax.imshow(data,aspect='auto',vmin=0,vmax=1,cmap='viridis')
    ax.set_xticks(range(len(data.columns)),data.columns,rotation=35,ha='right');ax.set_yticks(range(len(data)),data.index)
    ax.set(title=title,ylabel='Archived cluster');fig.colorbar(im,ax=ax,label=label,shrink=.85)
fig,ax=make(2)
for sample,g in a.groupby('sample_id'):
    ax[0].plot([10,15,20,30],[100*g[f'pass_qc_mt{t}'].mean() for t in [10,15,20,30]],marker='o',label=sample)
ax[0].set(title='a  Archived-cell retention by sample',xlabel='Mitochondrial RNA cutoff (%)',ylabel='Retained archived cells (%)',xticks=[10,15,20,30]);ax[0].legend(ncol=3,fontsize=10)
samples=sorted(a.sample_id.unique())
ax[1].boxplot([a.loc[a.sample_id.eq(s),'pct_counts_mt'] for s in samples],tick_labels=samples,showfliers=False)
ax[1].tick_params(axis='x',rotation=35);ax[1].set(title='b  Mitochondrial RNA in archived cells',ylabel='Mitochondrial RNA (%)');ax[1].axhline(20,color='gray',ls='--');ax[1].axhline(30,color='black',ls=':');save(fig,'Figure_S1_ab')
fig,ax=make(2)
ret=pd.DataFrame({str(t):a.groupby('original_cluster')[f'pass_qc_mt{t}'].mean() for t in [10,15,20,30]})
heat(fig,ax[0],ret,'c  Cluster retention across cutoffs','Fraction of archived cluster')
heat(fig,ax[1],fra,'d  Sample composition of archived clusters','Within-cluster sample fraction');save(fig,'Figure_S1_cd')
fig,ax=make(2)
for axis,qc,label in [(ax[0],30,'e'),(ax[1],20,'f')]:
    x=pd.read_csv(R/f'replay_inputs/cluster_V2/qc{qc}_sample_id_cell_labels.csv.gz')
    tab=pd.crosstab(x.original_cluster,x.new_cluster).reindex(range(21),fill_value=0)
    heat(fig,axis,tab.div(tab.sum(axis=1),axis=0),f'{label}  Sample-key Harmony, cutoff {qc}%','Fraction of archived cluster');axis.set_xlabel('New Leiden cluster (resolution 0.8)')
save(fig,'Figure_S1_ef')
fig,ax=make(2)
for (qc,rep),g in matches.groupby(['qc','representation']):
    ax[0].plot(g.original_cluster,g.maximum_jaccard,marker='.',label=f'{qc}% / {rep.replace("sample_id","sample-key")}')
ax[0].set(title='g  Maximum cluster correspondence',xlabel='Archived cluster',ylabel='Maximum Jaccard overlap',xticks=range(21),ylim=(0,1));ax[0].legend(ncol=2,fontsize=10)
ax[1].bar(range(6),metrics.ARI_original21,color=['#6c9e8f','#7d84b2','#d78c70']*2)
ax[1].set_xticks(range(6),[f'{x.qc}%\n{x.representation.replace("sample_id","sample-key")}\n{x.new_clusters} clusters' for x in metrics.itertuples()],fontsize=10)
ax[1].set(title='h  Agreement with archived 21 clusters',ylabel='Adjusted Rand index',ylim=(0,1));save(fig,'Figure_S1_gh')
fig,axis=make(1);bottom=np.zeros(21)
for ds,color in [('GSE165784','#287a8b'),('GSE245561','#bd7946')]:
    axis.bar(range(21),100*datasets[ds],bottom=bottom,label=ds,color=color);bottom+=100*datasets[ds]
axis.set(title='i  Dataset composition of archived clusters',xlabel='Archived cluster',ylabel='Within-cluster cells (%)',xticks=range(21),ylim=(0,100));axis.legend(ncol=2);save(fig,'Figure_S1_i')
print('Five readable Figure S1 parts generated from saved labels/composition tables.')
