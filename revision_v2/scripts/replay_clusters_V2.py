from pathlib import Path
import hashlib, json, os
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; W=R.parent
for directory in ['analysis/cluster_V2', 'audit', 'figures']:
    (R/directory).mkdir(parents=True, exist_ok=True)
os.environ['MPLCONFIGDIR']=str(R/'analysis/cluster_V2/matplotlib_cache')
S=R/'replay_inputs/cluster_V2'; H=S
a=pd.read_csv(S/'archived_16466_cell_qc_annotations.tsv.gz',sep='\t').set_index('cell_id')
assert len(a)==16466 and a.index.is_unique
a['original_cluster']=a.leiden_harmony_r0_8.astype(int)
mapping={**{s:'GSE165784' for s in ['GSM5049905','GSM5049906','GSM5277737','GSM5690478','GSM5690479']},**{s:'GSE245561' for s in ['GSM7845000','GSM7845001','GSM7845002','GSM7845003']}}
assert a.sample_id.map(mapping).eq(a.dataset).all()
assert all(idx.startswith(row.sample_id+'_') and idx[len(row.sample_id)+1:]==row.raw_barcode for idx,row in a.iterrows())
count=pd.crosstab(a.original_cluster,a.sample_id).reindex(range(21),fill_value=0)
frac=count.div(count.sum(axis=1),axis=0)
global_frac=a.sample_id.value_counts(normalize=True).reindex(count.columns)
enrich=frac.div(global_frac,axis=1)
dc=pd.crosstab(a.original_cluster,a.dataset).reindex(range(21),fill_value=0)
df=dc.div(dc.sum(axis=1),axis=0)
dom=pd.DataFrame({'cluster':count.index,'cells':count.sum(axis=1),'dominant_sample':frac.idxmax(axis=1),'dominant_sample_fraction':frac.max(axis=1),'dominant_dataset':df.idxmax(axis=1),'dominant_dataset_fraction':df.max(axis=1)})
dom['dominant_sample_enrichment']=[enrich.loc[r.cluster,r.dominant_sample] for r in dom.itertuples()]
dom['maximum_sample_enrichment']=enrich.max(axis=1).values
dom['sample_concentrated_gt50']=dom.dominant_sample_fraction.gt(.5)
assert dom.loc[dom.sample_concentrated_gt50,'cluster'].tolist()==[0,4,5,7,9,15,16,17]
for dataset in dc.columns:
    dom[dataset+'_cells']=dc[dataset].values
    dom[dataset+'_percentage']=100*df[dataset].values
for name,data in [('cluster_sample_counts',count),('cluster_sample_fractions',frac),('cluster_sample_enrichment',enrich),('cluster_dataset_counts',dc),('cluster_dataset_fractions',df)]:data.to_csv(R/'analysis/cluster_V2'/(name+'.csv'))
dom.to_csv(R/'analysis/cluster_V2/cluster_composition_summary.csv',index=False)
for table,label in [(count,'sample'),(dc,'dataset')]:
    long=table.rename_axis('cluster').reset_index().melt(id_vars='cluster',var_name=label,value_name='cell_count')
    long['percentage']=100*long.cell_count/long.cluster.map(count.sum(axis=1))
    if label=='sample':long['enrichment_vs_global_sample_fraction']=[enrich.loc[r.cluster,r.sample] for r in long.itertuples()]
    long.to_csv(R/'analysis/cluster_V2'/('cluster_'+label+'_composition_long.csv'),index=False)
summaries=[];matches=[];tabs={};prov=[]
prior=pd.read_csv(H/'cluster_summary.csv')
for qc in [30,20]:
    for rep in ['uncorrected','dataset','sample_id']:
        path=H/f'qc{qc}_{rep}_cell_labels.csv.gz'
        x=pd.read_csv(path,index_col=0);x.index=x.index.astype(str)
        assert x.index.is_unique and x.index.isin(a.index).all()
        old=a.loc[x.index,'original_cluster'].astype(int)
        assert np.array_equal(old,x.original_cluster.astype(int))
        assert a.loc[x.index,f'pass_qc_mt{qc}'].astype(bool).all()
        ari=adjusted_rand_score(old,x.new_cluster);nmi=normalized_mutual_info_score(old,x.new_cluster)
        tab=pd.crosstab(old,x.new_cluster).reindex(range(21),fill_value=0);tabs[(qc,rep)]=tab
        js=[]
        for cluster in range(21):
            vals=tab.loc[cluster]; nold=int(vals.sum()); nn=tab.sum(axis=0)
            jac=vals/(nold+nn-vals);b=jac.idxmax();js.append(float(jac[b]))
            matches.append(dict(qc=qc,representation=rep,original_cluster=cluster,best_new_cluster=int(b),maximum_jaccard=float(jac[b]),fraction_in_best_match=float(vals[b]/nold)))
        row=dict(qc=qc,representation=rep,cells=len(x),new_clusters=x.new_cluster.nunique(),ARI_original21=ari,NMI_original21=nmi,mean_maximum_jaccard=np.mean(js),median_maximum_jaccard=np.median(js),min_maximum_jaccard=min(js),max_maximum_jaccard=max(js))
        prev=prior[(prior.qc==qc)&(prior.representation==rep)].iloc[0]
        assert row['new_clusters']==prev.new_clusters and np.isclose(ari,prev.ARI_original21,atol=1e-12) and np.isclose(nmi,prev.NMI_original21,atol=1e-12)
        summaries.append(row)
        prov.append(dict(file=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),method='ARI/NMI/Jaccard recomputed from saved per-cell labels joined to archived cell IDs; no fresh Harmony fit claimed'))
s=pd.DataFrame(summaries);s.to_csv(R/'analysis/cluster_V2/partition_comparison_verified.csv',index=False)
pd.DataFrame(matches).to_csv(R/'analysis/cluster_V2/cluster_correspondence_verified.csv',index=False)
pd.DataFrame(prov).to_csv(R/'audit/CLUSTER_INPUT_PROVENANCE.tsv',sep='\t',index=False)
ret=[]
for t,expected in [(10,10713),(15,13820),(20,15429),(30,16466)]:
    n=int(a[f'pass_qc_mt{t}'].sum());assert n==expected
    ret.append(dict(threshold=t,retained_cells=n,percentage=100*n/len(a)))
pd.DataFrame(ret).to_csv(R/'analysis/cluster_V2/mitochondrial_retention_verified.csv',index=False)

# Rebuild the same a-h content from archived cell labels and add measured dataset composition in i.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none'})
fig=plt.figure(figsize=(20,27),layout='constrained');gs=fig.add_gridspec(5,2,height_ratios=[1,1,1,1,1.0]);axs=[fig.add_subplot(gs[i,j]) for i in range(4) for j in range(2)]; ax_i=fig.add_subplot(gs[4,:])
qcdata=pd.read_csv(S/'qc_sensitivity_per_sample.tsv',sep='\t')
for sample,g in qcdata.groupby('sample_id'):
    g=g.sort_values('mt_threshold');axs[0].plot(g.mt_threshold,100*g.archived_retained/g.archived_cells,marker='o',label=sample)
axs[0].set(title='a  Archived-cell retention by sample',xlabel='Mitochondrial RNA cutoff (%)',ylabel='Retained archived cells (%)',xticks=[10,15,20,30]);axs[0].legend(fontsize=8,ncol=3)
samples=sorted(a.sample_id.unique());axs[1].boxplot([a.loc[a.sample_id==x,'pct_counts_mt'] for x in samples],tick_labels=samples,showfliers=False);axs[1].tick_params(axis='x',rotation=40);axs[1].set(title='b  Mitochondrial RNA in archived cells',ylabel='Mitochondrial RNA (%)');axs[1].axhline(20,color='gray',ls='--');axs[1].axhline(30,color='black',ls=':')
def heat(ax,data,title,label):
    im=ax.imshow(data,aspect='auto',vmin=0,vmax=1,cmap='viridis');ax.set_xticks(range(len(data.columns)),data.columns,rotation=60,ha='right');ax.set_yticks(range(len(data)),data.index);ax.set(title=title,ylabel='Archived cluster');fig.colorbar(im,ax=ax,label=label,shrink=.7)
retention=pd.DataFrame({str(t):a.groupby('original_cluster')[f'pass_qc_mt{t}'].mean() for t in [10,15,20,30]}).reindex(range(21))
heat(axs[2],retention,'c  Archived-cluster retention across cutoffs','Fraction of archived cluster');heat(axs[3],frac,'d  Sample composition of archived clusters','Within-cluster sample fraction')
for ax,qc,label in [(axs[4],30,'e'),(axs[5],20,'f')]:
    tab=tabs[(qc,'sample_id')];heat(ax,tab.div(tab.sum(axis=1),axis=0),f'{label}  Sample-key Harmony, cutoff {qc}%','Fraction of archived cluster');ax.set_xlabel('New Leiden cluster (resolution 0.8)')
for (qc,rep),g in pd.DataFrame(matches).groupby(['qc','representation']):
    g=g.sort_values('original_cluster');axs[6].plot(g.original_cluster,g.maximum_jaccard,marker='.',label=f'{qc}% / {rep}')
axs[6].set(title='g  Best overlap with newly computed clusters',xlabel='Archived cluster',ylabel='Maximum Jaccard overlap',xticks=range(21),ylim=(0,1));axs[6].legend(ncol=2,fontsize=8)
xs=np.arange(len(s));axs[7].bar(xs,s.ARI_original21,color=['#6c9e8f','#7d84b2','#d78c70']*2);axs[7].set_xticks(xs,[f'{r.qc}%\n{r.representation}\n{r.new_clusters} clusters' for r in s.itertuples()],rotation=25,ha='right');axs[7].set(title='h  Partition agreement with archived 21 clusters',ylabel='Adjusted Rand index',ylim=(0,1))
bottom=np.zeros(21)
for ds,color in [('GSE165784','#287a8b'),('GSE245561','#bd7946')]:
    ax_i.bar(range(21),100*df[ds],bottom=bottom,label=ds,color=color);bottom+=100*df[ds]
ax_i.set(title='i  Dataset composition of archived clusters',xlabel='Archived cluster',ylabel='Within-cluster cells (%)',xticks=range(21),ylim=(0,100));ax_i.legend(ncol=2,loc='upper right')
fig.savefig(R/'figures/Figure_S1_V2.png',dpi=240);fig.savefig(R/'figures/Figure_S1_V2.svg');plt.close(fig)
result=dict(cells=len(a),samples=a.sample_id.nunique(),concentrated_clusters=dom.loc[dom.sample_concentrated_gt50,'cluster'].tolist(),dataset_majority_counts=dom.dominant_dataset.value_counts().to_dict(),dataset_gt90_counts=dom.loc[dom.dominant_dataset_fraction.gt(.9),'dominant_dataset'].value_counts().to_dict(),dataset_exclusive_clusters=dom.loc[dom.dominant_dataset_fraction.eq(1),'cluster'].tolist(),dataset_fraction_range=[float(df.GSE165784.min()),float(df.GSE165784.max())],partition_metrics=s.to_dict('records'),retention=ret)
(R/'analysis/cluster_V2/cluster_audit_summary.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
