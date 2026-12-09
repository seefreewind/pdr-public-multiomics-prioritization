"""Table-only replay; no external paths, downloads or modification of archived inputs."""
from pathlib import Path
import argparse,json
import pandas as pd,numpy as np
from scipy.stats import spearmanr,kendalltau
from statsmodels.stats.multitest import multipletests
parser=argparse.ArgumentParser();parser.add_argument('--inputs',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);a=parser.parse_args();a.output.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(a.inputs/'primary_rank_average_ties.csv').set_index('gene').sort_index();assert len(d)==430 and d.index.is_unique
specs={'scrna':(['n_scrna_clusters','max_scrna_logfoldchange','min_scrna_padj'],[False,False,True]),'bulk':(['n_FDR_support','n_nominal_support','n_positive_direction','n_negative_direction','proportion_concordant'],[False,False,False,True,False]),'finngen':(['finngen_best_p'],[True]),'twas':(['retina_twas_best_fdr_within_endpoint','retina_twas_best_p'],[True,True])}
r=pd.DataFrame(index=d.index)
for layer,(cols,asc) in specs.items():
 valid=pd.Series(True,index=d.index)
 if layer=='bulk':valid=d.n_evaluable.gt(0)
 if layer in ['finngen','twas']:
  pv='finngen_best_p' if layer=='finngen' else 'retina_twas_best_p';flag='finngen_mhc_locus_flag' if layer=='finngen' else 'retina_twas_mhc_caution_flag';valid=d[pv].notna()&~d[flag].astype(str).str.lower().eq('true')
 z=d.loc[valid,cols].sort_values(cols,ascending=asc,kind='stable');pos=pd.Series(np.arange(1,len(z)+1,dtype=float),index=z.index)
 observed=pos.groupby([z[c] for c in cols],dropna=False).transform('mean');r[layer]=observed.reindex(d.index).fillna(215.5)
r['score']=(431-r[list(specs)]).sum(axis=1);r['consensus_rank']=(-r.score).rank(method='average')
assert np.allclose(r.score,d.primary_genomic_score) and np.allclose(r.consensus_rank,d.primary_genomic_rank)
r['family_score']=(431-r[['scrna','bulk']]).sum(axis=1)/3+(431-r[['finngen','twas']]).sum(axis=1)/6
r['family_rank']=(-r.family_score).rank(method='average');r.to_csv(a.output/'rank_replay.tsv',sep='\t')
tw=pd.read_csv(a.inputs/'twas_all_models_audited.csv');pv=pd.to_numeric(tw['TWAS.P'],errors='coerce');valid=np.isfinite(pv)&pv.between(0,1);tw['endpoint_FDR']=np.nan;tw['global_FDR']=np.nan
for ep,idx in tw[valid].groupby('endpoint').groups.items():tw.loc[idx,'endpoint_FDR']=multipletests(pv.loc[idx],method='fdr_bh')[1]
tw.loc[valid,'global_FDR']=multipletests(pv[valid],method='fdr_bh')[1];assert (tw.endpoint_FDR-tw['TWAS.FDR.endpoint']).abs().max()<1e-10
tw.to_csv(a.output/'TWAS_BH_replay.tsv',sep='\t',index=False)
b=pd.read_csv(a.inputs/'archived_1720_CI_audited.csv');b['evaluable']=b.evaluable.astype(str).str.lower().eq('true');rows=[]
for gene,g in b.groupby('gene'):
 e=g[g.evaluable];strict=(e.log2FC.gt(0)&e.FDR.le(.05)).sum()>=2 and not e.log2FC.lt(0).any();rows.append({'gene':gene,'n_evaluable':len(e),'strict':strict,'complete_case_strict':strict and len(e)==4})
bc=pd.DataFrame(rows);bc.to_csv(a.output/'bulk_concordance.tsv',sep='\t',index=False);assert bc.strict.sum()==66 and bc.complete_case_strict.sum()==56
summary={'primary_rank_discrepancies':0,'genes':430,'family_rho':spearmanr(r.consensus_rank,r.family_rank).statistic,'family_kendall_tau':kendalltau(r.consensus_rank,r.family_rank).statistic,'bulk_strict':int(bc.strict.sum()),'bulk_complete_case_strict':int(bc.complete_case_strict.sum()),'TWAS_valid_records':int(valid.sum()),'TWAS_endpoint_FDR_records':int(tw.endpoint_FDR.le(.05).sum()),'TWAS_global_FDR_records':int(tw.global_FDR.le(.05).sum())}
for k in [10,20,30]:
 top=lambda c:set(r.sort_index().sort_values(c,kind='stable').index[:k]);summary[f'family_top{k}_overlap']=len(top('consensus_rank')&top('family_rank'))
(a.output/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
