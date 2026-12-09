"""Rebuild reviewer-facing figures from immutable source CSVs and plotting functions.

Run with Python; all outputs are confined to this script's directory.
"""
from __future__ import annotations
import ast
import argparse
import os
import hashlib
import json
import math
import textwrap
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import patches
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm, ListedColormap

OUT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--project-root', type=Path, default=None)
parser.add_argument('--figure3-only', action='store_true')
args = parser.parse_args()
SOURCE = args.project_root or Path(os.environ.get('PDR_PROJECT_ROOT', Path(__file__).resolve().parent / 'source_data'))
ARCHIVE = OUT / 'source_data'
DATA = OUT / 'saved_data'
DATA.mkdir(exist_ok=True)
checks = {}
legends = []
inputs = {}

def read(path):
    p = SOURCE / path
    if not p.exists():
        p = ARCHIVE / path
    inputs[path] = hashlib.sha256(p.read_bytes()).hexdigest()
    dest = ARCHIVE / path
    dest.parent.mkdir(parents=True, exist_ok=True)
    if p.resolve() != dest.resolve():
        dest.write_bytes(p.read_bytes())
    d = pd.read_csv(p)
    d.to_csv(DATA / p.name, index=False)
    return d

def source(n, filename):
    relative = f'figure{n}_human_genomics/scripts/{filename}'
    p = SOURCE / relative
    if not p.exists():
        p = ARCHIVE / relative
    inputs[relative] = hashlib.sha256(p.read_bytes()).hexdigest()
    dest = ARCHIVE / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    if p.resolve() != dest.resolve():
        dest.write_bytes(p.read_bytes())
    return p.read_text()

def style():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
                         'svg.fonttype':'none','axes.spines.top':False,
                         'axes.spines.right':False})

def save(fig, n):
    fig.canvas.draw()
    for ext in ('png','svg'):
        fig.savefig(OUT / f'Figure{n}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)

def functions_only(code, names, constants=()):
    tree = ast.parse(code)
    nodes = [ast.ImportFrom(module='__future__',names=[ast.alias(name='annotations')],level=0)]
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in names:
            nodes.append(node)
        elif isinstance(node, ast.Assign) and any(isinstance(t,ast.Name) and t.id in constants for t in node.targets):
            nodes.append(node)
    ns = dict(globals())
    exec(compile(ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[])), '<source-functions>', 'exec'),ns)
    return ns

def size_key(ax, scale, base=0, where=(1.02,0.1)):
    handles=[ax.scatter([],[],s=base+scale*p,c='#777777',label=f'{p}%') for p in (10,50,100)]
    return ax.legend(handles=handles,title='Cells expressing',loc='lower left',
                     bbox_to_anchor=where,frameon=False,fontsize=8,title_fontsize=8,labelspacing=1.2)

def figure2():
    s=source(2,'07_assemble_figure2.py')
    ns=functions_only(s, ['label_celltype','panel_letter','draw_panel_a','draw_umap','draw_panel_f'],
                      ['CELLTYPE_ORDER','CELLTYPE_LABELS','CELLTYPE_COLORS','DATASET_COLORS'])
    tables={k:read('figure2_human_genomics/data/processed/'+v) for k,v in {
        'umap':'figure2_umap_coordinates.csv','marker_matrix':'figure2_marker_dotplot_matrix.csv',
        'candidate_matrix':'figure2_candidate_gene_matrix.csv','sample_expression':'figure2_sample_celltype_expression.csv',
        'celltype_counts':'figure2_sample_celltype_counts.csv'}.items()}
    dfs={k:read('results/scrna/qc/'+v) for k,v in {'raw_qc':'raw_sample_qc_summary.csv','filtered_qc':'filtered_sample_qc_summary.csv'}.items()}
    style()
    fig=plt.figure(figsize=(15,20),layout='constrained')
    gs=fig.add_gridspec(4,3,height_ratios=[1.3,2.3,1.6,1.8])
    a,b,c=[fig.add_subplot(gs[0,i]) for i in range(3)]
    ns['draw_panel_a'](a,dfs)
    ns['draw_umap'](b,tables['umap'],'final_cell_type',ns['CELLTYPE_COLORS'],'Cell types','B')
    ns['draw_umap'](c,tables['umap'],'dataset',ns['DATASET_COLORS'],'Datasets','C')
    b.legend(fontsize=8,markerscale=4,loc='upper left',bbox_to_anchor=(0,-.12),frameon=False)
    genes=tables['candidate_matrix'].sort_values('gene_rank_in_v7_available_scRNA').gene.drop_duplicates().tolist()
    for row,key,letter,title in [(1,'marker_matrix','D','Annotation markers'),(2,'candidate_matrix','E','Candidate localization')]:
        ax=fig.add_subplot(gs[row,:])
        d=tables[key]; gg=d.gene.drop_duplicates().tolist() if key=='marker_matrix' else genes
        ctypes=ns['CELLTYPE_ORDER']
        sc=ax.scatter(d.cell_type.map({v:i for i,v in enumerate(ctypes)}),d.gene.map({v:i for i,v in enumerate(gg)}),
                      s=4+2*d.pct_expressing,c=d.z_mean_expression_by_gene.clip(-1.8,1.8),cmap='RdBu_r',vmin=-1.8,vmax=1.8)
        ax.set(xticks=range(len(ctypes)),xticklabels=[ns['label_celltype'](v) for v in ctypes],yticks=range(len(gg)),yticklabels=gg,
               ylim=(len(gg)-.3,-.7),title=f'{letter}  {title}')
        ax.tick_params(labelsize=9)
        fig.colorbar(sc,ax=ax,pad=.02,fraction=.025,label='Within-gene mean expression z score (clipped ±1.8)')
        size_key(ax,2,4)
    ax=fig.add_subplot(gs[3,:]);ns['draw_panel_f'](ax,tables,genes)
    ax.tick_params(labelsize=9);ax.xaxis.label.set_size(10)
    leg=ax.legend(handles=[Line2D([],[],marker='o',ls='',color=v,label=k) for k,v in ns['DATASET_COLORS'].items() if k!='PVR_excluded'],loc='upper right',frameon=False)
    ax.add_artist(leg);size_key(ax,.8,12)
    fig.suptitle('Figure 2. Cell-type-resolved PDR lesion context',fontsize=15,fontweight='bold')
    checks['Figure2']={'umap_cells':len(tables['umap']),'samples':tables['umap'].sample_id.nunique(),'coordinate_recalculation':False}
    legends.append('## Figure 2. Cell-type-resolved PDR lesion context\n\nA, Raw and QC-retained cells per sample; the PVR sample is excluded from retained PDR cells. B–C, Identical saved Harmony-integrated UMAP coordinates for all retained cells, colored by annotated cell type or dataset; no coordinates were recomputed or cells subsampled. D, Canonical marker expression. E, Candidate expression in the original scRNA-supported v7 order (not the primary genomic ranking). D–E circle area is 4 + 2 × percentage expressing; color is within-gene z-scored mean log-normalized expression clipped at ±1.8. F, Each point is a sample-level mean log-normalized expression in the full-object dominant cell type, restricted to sample–cell-type groups with at least 10 cells. Color denotes dataset; area is 12 + 0.8 × percentage expressing. Dataset offsets and deterministic vertical spacing separate samples without changing expression values. All summaries are descriptive; cells are not inferential replicates and no disease-control test is implied.')
    save(fig,2)

def figure3():
    audit_relative = 'bulk_audit/archived_1720_CI_audited.csv'
    audit_path = ARCHIVE / audit_relative
    if not audit_path.exists():
        original = OUT.parent / audit_relative
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        audit_path.write_bytes(original.read_bytes())
    audited = read(audit_relative)
    refit_status = read('bulk_audit/refit_status.csv').set_index('dataset')
    assert refit_status.loc[['GSE94019','GSE60436','GSE160306'],'status'].eq('EXACT_VERIFIED').all()
    gse160_verified = read('bulk_audit/GSE160306_verified_430_CI.csv')
    original = read('results/bulk_evidence/bulk_evidence_reclassified.csv')
    keys = ['gene','dataset']
    assert not audited.duplicated(keys).any()
    aligned = original.merge(audited,on=keys,suffixes=('_original','_audit'),validate='one_to_one')
    assert len(aligned) == len(original) == len(audited)
    for column in ['log2FC','P','FDR']:
        np.testing.assert_allclose(aligned[column+'_original'],aligned[column+'_audit'],rtol=1e-12,atol=0,equal_nan=True)
    verified = audited.dataset.isin(['GSE94019','GSE60436','GSE160306/GSE160310']) & audited.CI_status.eq('verified_exact_refit')
    assert audited.loc[verified,['CI_lower','CI_upper','df_total']].notna().all().all()
    recovered160 = audited.loc[verified & audited.dataset.eq('GSE160306/GSE160310')].merge(
        gse160_verified,on='gene',suffixes=('_audit','_refit'),validate='one_to_one')
    for column in ['CI_lower','CI_upper']:
        np.testing.assert_allclose(recovered160[column],recovered160[column+'_exact'],rtol=1e-12,atol=0)
    audited.loc[~verified,['CI_lower','CI_upper']] = np.nan
    exact_lookup = audited.set_index(keys)
    s=source(3,'12_rebuild_from_reclassified_bulk.py')
    s=s[s.index('effects ='):s.index('for fmt,dpi')]
    s=s.replace('pd.read_csv(PROJECT / ', 'read(').replace('"results/target_scoring/primary_genomic_ranking.csv"','"results/ranking/selected_primary_ranking_neutral.csv"')
    s=s.replace('figsize=(7.08, 7.55)','figsize=(15, 15)')
    s=s.replace('rep = [g for g in ["COL5A1","FN1","CFH","SPARC","CTSB","CDH6"] if g in top]', 'rep = top[:6]')
    c_start=s.index('# C. forest');c_end=s.index('# D. categorical')
    section=s[c_start:c_end].replace('r=effects[(effects.gene==g)&(effects.dataset==d)].iloc[0]',
                                    'r=exact_lookup.loc[(g,d)]')
    section=section.replace('if pd.notna(r.CI_lower):','if pd.notna(r.CI_lower) and pd.notna(r.CI_upper):')
    s=s[:c_start]+section+s[c_end:]
    s=s.replace('fontsize=6','fontsize=9').replace('fontsize=7','fontsize=10').replace('fontsize=8','fontsize=11')
    s=s.replace('bbox_to_anchor=(0,-.35)','bbox_to_anchor=(0,-.38)')
    ns=dict(globals(),PROJECT=SOURCE,exact_lookup=exact_lookup)
    exec(s,ns)
    ns['axE'].legend(fontsize=9,loc='upper left',bbox_to_anchor=(0,-.22),frameon=False)
    ax=ns['axC']; old=ax.get_legend();ax.add_artist(old)
    ax.legend(handles=[Line2D([],[],color='#555555',marker=m,ls='',label=l) for m,l in [('o','FDR ≤ 0.05'),('s','FDR > 0.05 or unavailable')]],loc='upper right',frameon=False,fontsize=9)
    ax.text(.02,.02,'Lines: verified exact moderated-df 95% CIs only; otherwise point only',transform=ax.transAxes,fontsize=9)
    checks['Figure3']={'top15':ns['top'],'effect_rows':len(ns['effects']),'edgeR_CI_drawn':False,
                      'interval_method':'Verified exact moderated-df 95% CIs for all three limma datasets; edgeR point-only',
                      'verified_rows_in_audit':int(verified.sum()),'coefficient_P_FDR_unchanged':True,
                      'all_1720_rows_checked':len(aligned),'GSE160306_CI_drawn':True,
                      'verified_CI_rows_by_dataset':audited.loc[verified].groupby('dataset').size().to_dict(),
                      'refit_status_all_three_exact_verified':True,
                      'other_panels_use_original_tables':True}
    legends.append('## Figure 3. External transcriptomic evidence\n\nA, Dataset designs and platform-appropriate models, with sample numbers taken from the original plotting workflow. B, Dataset-specific disease-minus-reference log2 fold changes for the first 15 rows of the CURRENT selected neutral primary ranking; asterisks mark FDR ≤ 0.05 across the tested gene set within each dataset. Color is signed log2 fold change. C, The first six of those 15 genes in the same ranking order. Dataset colors are keyed; circles indicate FDR ≤ 0.05 and squares all other available estimates. Horizontal lines show source-provided 95% confidence limits only. GSE102485 edgeR quasi-likelihood results are point-only: no confidence intervals were reconstructed. D, Source support tiers: positive FDR-supported increase; nominal positive increase; positive but nonsignificant direction; opposite/nonpositive direction; unavailable/unmapped. E, Number of evaluable comparisons, positive directions and FDR-supported comparisons, as nested bars (not additive categories). Dataset contrasts differ in tissue, cell enrichment and disease stage; consistency is external evidence, not matched-cohort or causal validation.')
    legends[-1] = legends[-1].replace('Horizontal lines show source-provided 95% confidence limits only.',
        'Horizontal lines show verified exact 95% confidence intervals using recovered limma moderated total degrees of freedom (df.total) for GSE94019, GSE60436 and covariate-adjusted/repeated-donor GSE160306/GSE160310 rows marked verified_exact_refit in the latest archived audit table. All three limma refits have EXACT_VERIFIED status. Unavailable/unmapped estimates have no interval; edgeR intervals remain unavailable and its available estimates are point-only. No approximate intervals are used. Coefficients, P values and FDR are verified unchanged against the original 1,720-row table; all other panels retain their original tables and ranking. These are model-specific intervals, not a claim of harmonized models.')
    save(ns['fig'],3)

def figure4():
    s=source(4,'06_assemble_figure4.py')
    names=[n.name for n in ast.parse(s).body if isinstance(n,ast.FunctionDef) and n.name not in ('main','assemble','build_reports','legend_and_qc','save_panel','build_wireframe')]
    const=['ENDPOINTS','FG','FG_DARK','TW','TW_DARK','POS','NEG','NS','NOVALID','TEXT','SUB']
    ns=functions_only(s,names,const)
    d={k:read(v) for k,v in {'target':'results/target_scoring/target_priority_v7_retina_twas.csv','finngen':'results/genetic_evidence/finngen_r13_nearest_gene_candidate_evidence.csv','twas':'results/genetic_evidence/eyegex_candidate_retina_fusion_twas_all_results.csv','best':'results/genetic_evidence/eyegex_candidate_retina_fusion_twas_best_by_gene.csv','table':'manuscript/human_genomics/tables/updated_table3.csv'}.items()}
    genes=ns['choose_genes'](d['target'],d['table'],d['finngen'],d['best'])
    style();fig=plt.figure(figsize=(17,14),layout='constrained');gs=fig.add_gridspec(3,3,height_ratios=[.65,2.5,1.5])
    ns['draw_panel_A'](fig.add_subplot(gs[0,:]))
    b,c,a=[fig.add_subplot(gs[1,i]) for i in range(3)]
    ns['draw_panel_B'](b,ns['prep_finngen'](d['finngen'],genes),genes)
    ns['draw_panel_C'](c,ns['prep_twas'](d['twas'],genes),genes)
    for t in list(c.texts):
        if t.get_text() == 'FDR within tested candidate models per endpoint':
            t.remove()
    b.legend(handles=[Line2D([],[],marker='o',ls='',color='#C9782D',markersize=np.sqrt(18+7*p),label=f'−log10(P)={p}') for p in (2,8,20)],loc='upper left',bbox_to_anchor=(0,-.08),fontsize=8,frameon=False)
    c.legend(handles=[Line2D([],[],marker='o',ls='',color='#777777',markersize=np.sqrt(18+10*p),label=f'−log10(P)={p}') for p in (2,6,12)],loc='upper left',bbox_to_anchor=(0,-.08),fontsize=8,frameon=False)
    ns['draw_panel_D'](a,d['target'],genes)
    dd=d['target'];valid=dd.finngen_best_pval.notna() & dd.retina_twas_best_p.notna() & ~dd.finngen_mhc_locus_flag.fillna(False).astype(bool) & ~dd.retina_twas_mhc_caution_flag.fillna(False).astype(bool)
    a.set_xlim(-.2,(-np.log10(dd.loc[valid,'finngen_best_pval'].clip(lower=1e-300))).max()+1)
    a.set_ylim(-.1,(-np.log10(dd.loc[valid,'retina_twas_best_p'].clip(lower=1e-300))).max()+.5)
    hs=[Line2D([],[],marker='o',ls='',color=col,label=lab) for col,lab in [('#2D6A8E','Legacy v7 rank ≤30'),('#90AFC5','Legacy v7 rank 31–100'),('#CCCCCC','Legacy v7 rank >100')]]
    hs += [Line2D([],[],marker=m,ls='',color='#555555',label=l) for m,l in [('^','TWAS FDR ≤0.05'),('o','TWAS P ≤0.05, FDR >0.05/NA'),('s','TWAS P >0.05')]]
    a.legend(handles=hs,fontsize=8,loc='upper right',frameon=False)
    ns['draw_panel_E'](fig.add_subplot(gs[2,:]),ns['profile_rows'](d['target'],genes[:9]))
    for ax in fig.axes:
        for t in ax.texts:
            t.set_fontsize(max(t.get_fontsize(),8))
    ax.tick_params(labelsize=9)
    checks['Figure4']={'selected_genes':genes,'cross_evidence_points':int(valid.sum()),'missing_or_MHC_excluded':int((~valid).sum()),'axis_quantile_clipping_removed':True}
    legends.append('## Figure 4. Genetic and retinal regulatory support\n\nA, FinnGen R13 endpoints and candidate-level EyeGEx/FUSION TWAS workflow. B, Best nearest-gene P value per gene/endpoint. Area = 18 + 7 × min(−log10 P,20); orange shades indicate P <5×10⁻⁸, <10⁻⁵ and <10⁻³ (dark to light), hollow orange circles 0.001≤P<0.05, and gray crosses P≥0.05. Dark outlines flag MHC caution for filled circles. C, Best valid TWAS model per gene/endpoint. Area = 18 + 10 × min(−log10 P,12); red/blue denotes nonnegative/negative Z; opacity denotes nominal P≤0.05 versus P>0.05. Dark-purple/light-purple rings mark endpoint candidate-model FDR≤0.05/0.10; white edges denote other FDR values. Hatched boxes denote no valid P; absent entries have no mark. DM_RET, STRICT and EXMORE denote DM_RETINOPATHY and its _STRICT/_EXMORE endpoints. D, All non-MHC candidates with both best P values available, retaining the original legacy-v7 rank color and TWAS marker definitions shown in the key. No quantile-based axis clipping is applied. Dotted references: FinnGen P=0.001 and TWAS P=0.05. E, Representative profiles with endpoint, P, FDR, Z and MHC flag; NA denotes unavailable. Nearest-gene screening is locus evidence, not fine mapping; candidate-level TWAS does not establish colocalization or causality.')
    save(fig,4)

def figure5():
    s=source(5,'09_build_sensitivity_aware_figure5.py')
    s=s[s.index('rank ='):s.index('for fmt,dpi')]
    s=s.replace('pd.read_csv(PROJECT / ', 'read(').replace('figsize=(8.1,7.65)','figsize=(16,17)')
    start=s.index('# B availability');end=s.index('# C secondary')
    s=s[:start]+'''# B continuous observed-layer rank percentiles; missing never imputed for display.
layers=['scrna','bulk','finngen','twas']
mat=[]
for layer in layers:
    available=rank[layer+'_available'].astype(bool)
    vals=rank.loc[available,layer+'_observed_rank']
    pct=100*(1-vals.rank(method='average',pct=True))
    mat.append(top.gene.map(dict(zip(rank.loc[available,'gene'],pct))))
mat=np.array(mat,dtype=float).T
cmap=mpl.colormaps['viridis'].copy();cmap.set_bad('#D9D9D9')
im=axs[1].imshow(np.ma.masked_invalid(mat),aspect='auto',cmap=cmap,vmin=0,vmax=100)
for i,j in zip(*np.where(~np.isfinite(mat))):axs[1].text(j,i,'×',ha='center',va='center')
axs[1].set_xticks(range(4),['scRNA','bulk','FinnGen','TWAS'],rotation=35,ha='right')
axs[1].set_yticks(range(len(top)),top.gene)
axs[1].set_title('B  Observed-layer evidence percentile',loc='left',fontweight='bold')
fig.colorbar(im,ax=axs[1],fraction=.04,label='Higher = stronger layer evidence')
axs[1].legend(handles=[patches.Patch(facecolor='#D9D9D9',label='× Missing / unavailable')],loc='upper left',bbox_to_anchor=(0,-.22),frameon=False)
pd.DataFrame(mat,index=top.gene,columns=layers).to_csv(DATA/'Figure5B_percentiles.csv')
''' +s[end:]
    s=s.replace('axs[3].set_xlim(0,200);axs[3].set_ylim(200,0)', 'axs[3].set_xlim(0,len(rank)+1);axs[3].set_ylim(len(rank)+1,0)')
    s=s.replace('fontsize=6','fontsize=9').replace('fontsize=7','fontsize=10')
    ns=dict(globals(),PROJECT=SOURCE);exec(s,ns)
    ns['axs'][2].legend(handles=[patches.Patch(color='#D6C5A7',label='Score > 0'),patches.Patch(color='#F3F4F6',label='No positive score (zero/NA)')],loc='upper left',bbox_to_anchor=(0,-.22),frameon=False,fontsize=8)
    checks['Figure5']={'top12':ns['top'].gene.tolist(),'percentile_definition':'100*(1-average percentile rank of observed rank); available genes only per layer','B_missing':int((~np.isfinite(ns['mat'])).sum()),'all_rank_points_in_axes':True}
    legends.append('## Figure 5. Prioritization and sensitivity to evidence definitions\n\nA, Top 12 genes in the original average-tie selected primary ordering (primary rank, then gene); scores are unchanged unweighted Borda-style consensus scores with the neutral missing-evidence rule, not probabilities or effect sizes. B, Continuous evidence percentile = 100 × (1 − average percentile rank of the saved observed-layer rank), calculated among available genes separately for scRNA, bulk, FinnGen and TWAS. Higher color values mean stronger within-layer ranking; tied ranks remain tied. Missing/unavailable layers are gray with ×, never assigned a displayed percentile or replaced by neutral values. This display transform does not alter scores. C, Secondary annotations only: tan means positive source score; pale means zero or unavailable (not evidence of biological absence). Columns denote protein, curated program, OCTA context and druggability; none contributes to the primary score. D, All candidate ranks under bottom, neutral, available-layer-normalized and legacy-v7 definitions; dashed line is equality. E, Saved top-30 overlap after each layer is removed. F, Source minimum–maximum rank range across evidence-definition scenarios for the selected top 20, with selected rank as a dot; ranges are sensitivity intervals, not confidence intervals. No patient-level imaging–omics linkage or uniquely determined causal ordering is established.')
    save(ns['fig'],5)

if __name__=='__main__':
    style()
    if args.figure3_only:
        prior=json.loads((OUT/'checks.json').read_text())
        figure3()
        path=OUT/'figure_legends.md'
        content=path.read_text();start=content.index('## Figure 3.');end=content.index('## Figure 4.')
        path.write_text(content[:start]+legends[0]+'\n\n'+content[end:])
        prior['checks'].update(checks);prior['source_sha256'].update(inputs)
        (OUT/'checks.json').write_text(json.dumps(prior,indent=2))
        path=OUT/'README.md';lines=path.read_text().splitlines()
        lines=[('- Figure 3C: verified exact moderated-df (limma df.total) 95% CIs are shown for all three limma datasets: GSE94019, GSE60436 and GSE160306/GSE160310, using rows flagged verified_exact_refit. All three refit statuses are EXACT_VERIFIED. Unavailable/unmapped rows have no interval; edgeR remains point-only. No approximate intervals are drawn. All 1,720 coefficients, P values and FDR values were checked unchanged; other panels and ranking retain original inputs. This does not imply model harmonization. Archived inputs: `source_data/bulk_audit/archived_1720_CI_audited.csv`, `source_data/bulk_audit/refit_status.csv`, `source_data/bulk_audit/GSE160306_verified_430_CI.csv`. Rebuild: `python3 build_figures.py --project-root ./source_data --figure3-only`.') if line.startswith('- Figure 3C') else line for line in lines]
        path.write_text('\n'.join(lines)+'\n')
        print(json.dumps(checks,indent=2));raise SystemExit(0)
    figure2();figure3();figure4();figure5()
    (OUT/'figure_legends.md').write_text('\n\n'.join(legends)+'\n')
    (OUT/'checks.json').write_text(json.dumps({'checks':checks,'source_sha256':inputs},indent=2))
    (OUT/'README.md').write_text('''# Revised figures 2–5

Python-only quantitative grids. Source observations, scores, ranks and support tiers are preserved; no new analysis or simulated data. PNG (300 dpi) and editable-text SVG only. Output root is always the build script folder.

## Rebuild

Requires Python with numpy, pandas and matplotlib. The build uses vendored source plotting functions; the complete source project is not required for these figures.

```sh
python3 build_figures.py --project-root ./source_data
# Alternatively: PDR_PROJECT_ROOT=./source_data python3 build_figures.py
```

CLI overrides the environment; otherwise the original local project path is tried, with per-file archive fallback. Relative roots are relative to the working directory. Missing both local and archived inputs fails explicitly. CSV inputs and the four plotting scripts are mirrored byte-for-byte under source_data, with SHA-256 values in checks.json. saved_data holds convenient plotting-table copies and the displayed Figure5B percentiles.

## Exact Required Sources

'''+ '\n'.join('- `source_data/'+p+'`' for p in inputs)+'''

## Scope and Limitations

- Figure 1 was not edited or copied by this figure-only task. The submission-package owner must preserve the original Figure 1 unchanged.
- The original external data link is reported broken; this archive does not repair it or establish reproducibility of upstream analyses. It supports figure regeneration from existing result tables only.
- Figure 3C uses the first six current top-15 genes. Verified exact moderated-df (limma df.total) 95% CIs are shown for all three limma datasets (GSE94019, GSE60436, GSE160306/GSE160310) where verified_exact_refit is recorded; all three refits are EXACT_VERIFIED. EdgeR is point-only; unavailable/unmapped estimates have no interval. No approximate intervals are drawn. All 1,720 coefficients, P values and FDR values are checked unchanged. Other panels and ranking retain original inputs. Model-specific interval recovery does not imply harmonized models. The latest audited table, refit_status.csv and GSE160306_verified_430_CI.csv are archived under source_data/bulk_audit. To rebuild only Figure 3, append --figure3-only.
- Figure 4D retains the source non-MHC restriction, with counts in checks.json. Missing joint evidence and MHC candidates are excluded there, not interpreted as negative results. All jointly evaluable non-MHC points are shown without quantile axis clipping.
- Figure 5B uses observed-layer rank percentiles with explicit missing encoding. All top-12 displayed genes have available evidence in all four layers, so no missing cells occur in that subset. Secondary annotation zero and NA are deliberately grouped as no positive score and labeled accordingly.
- Figures use large native canvases for readable dense labels. Any submission-size reduction needs a new final-size readability check; these exports do not establish journal production compliance.
- Static preflight parses correctly and finds no simulated data or cross-language plotting. Its PDF/TIFF requirements conflict with the requested PNG/SVG-only contract, and its literal-pattern checks miss dynamically assembled exports/font settings. No PDF was made.
- Full figures were visually inspected; Figure 3D legend was moved below rotated labels following inspection. Legends and visual keys accompany quantitative encodings. No DOCX/manuscript edits or source-project writes are performed.
''')
    print(json.dumps(checks,indent=2))
