"""Compare paired intervention responses within and between posterior populations.

Uses validated completed confirmation results. Generated outputs remain outside
Git. Response overlap and baseline associations are exploratory model results,
without dose equivalence, clinical thresholds or causal biomarker interpretation.
"""
from __future__ import annotations
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,rankdata
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.baseline_response_analysis import FEATURES

CASES={
    'added_nivolumab':('posterior_v2','original:nivo_vs_original:gvax'),
    'collagen_half':('posterior_v2','production_50pct:gvax_vs_original:gvax'),
    'CXCL12_tenth':('stromal_v3','cxcl12_tenth:gvax_vs_original:gvax'),
    'collagen_and_CXCL12':('stromal_v3','combined_tenth:gvax_vs_original:gvax'),
    'toward_iCAF':('posterior_v2','toward_iCAF:gvax_vs_original:gvax'),
    'toward_myCAF':('posterior_v2','toward_myCAF:gvax_vs_original:gvax'),
    'macrophage_recruitment_tenth':('posterior_v2','recruitment_tenth:gvax_vs_original:gvax'),
    'macrophage_M1_4x':('posterior_v2','M1_transition_4x:gvax_vs_original:gvax'),
}
KEYS=['population_id','sample_index','day']


def rho(x,y):
    x,y=np.asarray(x,float),np.asarray(y,float);ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<5 or np.unique(x[ok]).size<2 or np.unique(y[ok]).size<2:return np.nan
    return float(spearmanr(x[ok],y[ok]).statistic)


def partial_rank_correlation(x,y,control):
    x,y,z=(np.asarray(a,float) for a in (x,y,control))
    ok=np.isfinite(x)&np.isfinite(y)&np.isfinite(z)
    if ok.sum()<6:return np.nan
    x,y,z=(rankdata(a[ok]) for a in (x,y,z))
    design=np.column_stack((np.ones(len(z)),z))
    rx=x-design@np.linalg.lstsq(design,x,rcond=None)[0]
    ry=y-design@np.linalg.lstsq(design,y,rcond=None)[0]
    if np.std(rx)<1e-10 or np.std(ry)<1e-10:return np.nan
    return float(np.corrcoef(rx,ry)[0,1])


def pair_statistics(panel):
    correlations=[];overlap=[]
    for (pop,day),g in panel.groupby(['population_id','day']):
        for a,b in combinations(CASES,2):
            x,y=g[a],g[b]
            correlations.append(dict(population_id=pop,day=day,intervention_a=a,intervention_b=b,n=len(g),spearman_rho=rho(x,y)))
            # Top-quartile response is relative to each intervention's own
            # distribution and need not represent an absolute cancer reduction.
            high_a=x>=x.quantile(.75);high_b=y>=y.quantile(.75)
            both=high_a&high_b;expected=float(high_a.mean()*high_b.mean())
            overlap.append(dict(population_id=pop,day=day,intervention_a=a,intervention_b=b,n=len(g),
                n_top_a=int(high_a.sum()),n_top_b=int(high_b.sum()),n_top_both=int(both.sum()),
                fraction_top_a_also_top_b=float(both.sum()/high_a.sum()),
                enrichment_vs_independence=float(both.mean()/expected)))
    return pd.DataFrame(correlations),pd.DataFrame(overlap)


def summarize_correlations(frame,keys):
    rows=[]
    for names,g in frame.groupby(keys):
        if not isinstance(names,tuple):names=(names,)
        values=g.spearman_rho.dropna()
        rows.append(dict(zip(keys,names))|dict(n_populations_defined=len(values),median_rho=values.median(),
            q10_rho=values.quantile(.1),q90_rho=values.quantile(.9),
            n_positive=int((values>0).sum()),n_negative=int((values<0).sum())))
    return pd.DataFrame(rows)


def analyze(root,out):
    out.mkdir(parents=True,exist_ok=True);frames={};hashes={}
    for name in sorted({source for source,_ in CASES.values()}):
        path=root/f'results_{name}'/'validated_paired_effects.csv'
        hashes[str(path)]=shared.sha256(path);frames[name]=pd.read_csv(path)
    # The repeated original and collagen contrasts must agree across sources.
    overlaps=frames['posterior_v2'].merge(frames['stromal_v3'],on=KEYS+['comparison'],suffixes=('_a','_b'))
    if overlaps.empty:raise ValueError('sources have no shared controls')
    if not np.allclose(overlaps.cancer_cells_change_pct_a,overlaps.cancer_cells_change_pct_b,rtol=1e-10,atol=1e-10,equal_nan=True):
        raise ValueError('shared source contrasts disagree')
    long=[]
    for label,(source,comparison) in CASES.items():
        f=frames[source];g=f[f.comparison==comparison].copy()
        if g.empty or g.duplicated(KEYS).any():raise ValueError('missing or duplicate paired effects')
        g['intervention']=label;g['cancer_reduction_pct']=-g.cancer_cells_change_pct
        long.append(g[KEYS+['intervention','cancer_reduction_pct','cancer_cells_difference','assignment_multiplicity']])
    long=pd.concat(long,ignore_index=True)
    wide=long.pivot(index=KEYS,columns='intervention',values='cancer_reduction_pct')
    absolute=long.assign(absolute_reduction=lambda f:-f.cancer_cells_difference).pivot(index=KEYS,columns='intervention',values='absolute_reduction')
    absolute.columns=['absolute_reduction__'+c for c in absolute.columns]
    absolute=absolute.reset_index()
    endpoint_path=root/'results_posterior_v2/endpoints.csv'
    hashes[str(endpoint_path)]=shared.sha256(endpoint_path)
    control=pd.read_csv(endpoint_path)
    control=control[(control.case=='original')&(control.arm=='gvax')][KEYS+['cancer_cells']].rename(columns={'cancer_cells':'control_cancer_cells'})
    if control.duplicated(KEYS).any():raise ValueError('duplicate original control')
    excluded=wide[wide.isna().any(axis=1)].reset_index()[KEYS]
    panel=wide.dropna().reset_index();panel.columns.name=None
    panel=panel.merge(absolute,on=KEYS,validate='one_to_one').merge(control,on=KEYS,validate='one_to_one')
    baseline_path=shared.ROOT/'artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet'
    hashes[str(baseline_path)]=shared.sha256(baseline_path)
    feature_names=[*FEATURES,'tumor_volume_ml']
    baseline=pd.read_parquet(baseline_path,columns=['sample_index','status']+[f'{f}@0' for f in feature_names])
    baseline=baseline.rename(columns={f'{f}@0':f'baseline__{f}' for f in feature_names})
    if baseline.sample_index.duplicated().any():raise ValueError('duplicate baseline patient')
    panel=panel.merge(baseline,on='sample_index',how='left',validate='many_to_one')
    if panel.status.isna().any() or (panel.status!=0).any():raise ValueError('missing or failed baseline')
    associations=[];magnitudes=[];thresholds=[]
    for (pop,day),g in panel.groupby(['population_id','day']):
        for intervention in CASES:
            x=g[intervention]
            magnitudes.append(dict(population_id=pop,day=day,intervention=intervention,n=len(g),
                q10=x.quantile(.1),median=x.median(),q90=x.quantile(.9),fraction_reduced=(x>0).mean()))
            for cutoff in (0.,1.,5.,10.):
                thresholds.append(dict(population_id=pop,day=day,intervention=intervention,threshold_pct=cutoff,n=len(g),fraction_above=float((x>cutoff).mean())))
            for feature in feature_names:
                associations.append(dict(population_id=pop,day=day,intervention=intervention,baseline_feature=feature,n=len(g),
                    spearman_rho=rho(g['baseline__'+feature],x)))
    correlations,overlap=pair_statistics(panel)
    sensitivities=[]
    for (population,day),g in panel.groupby(['population_id','day']):
        for a,b in combinations(CASES,2):
            for method,value in [('absolute_cell_reduction',rho(g['absolute_reduction__'+a],g['absolute_reduction__'+b])),
                ('partial_rank_given_control_cancer',partial_rank_correlation(g[a],g[b],g.control_cancer_cells))]:
                sensitivities.append(dict(population_id=population,day=day,intervention_a=a,intervention_b=b,method=method,n=len(g),spearman_rho=value))
    sensitivities=pd.DataFrame(sensitivities)
    associations=pd.DataFrame(associations);magnitudes=pd.DataFrame(magnitudes)
    pair_summary=summarize_correlations(correlations,['day','intervention_a','intervention_b'])
    feature_summary=summarize_correlations(associations,['day','intervention','baseline_feature'])
    # Between-population patterns are a separate, small-N descriptive analysis.
    pop=panel.groupby(['population_id','day'])[[*CASES,*['baseline__'+f for f in feature_names]]].median().reset_index()
    between=[]
    for day,g in pop.groupby('day'):
        for intervention in CASES:
            for feature in feature_names:
                between.append(dict(day=day,intervention=intervention,baseline_feature=feature,n_populations=len(g),
                    spearman_rho=rho(g['baseline__'+feature],g[intervention])))
    outputs=dict(response_correlation_sensitivities=sensitivities,
        response_sensitivity_summary=summarize_correlations(sensitivities,['day','intervention_a','intervention_b','method']),
        paired_patient_panel=panel,nonfinite_effect_exclusions=excluded,population_effect_sizes=magnitudes,
        within_population_response_correlations=correlations,response_correlation_summary=pair_summary,
        top_quartile_overlap=overlap,within_population_baseline_associations=associations,baseline_association_summary=feature_summary,
        between_population_baseline_associations=pd.DataFrame(between),population_response_thresholds=pd.DataFrame(thresholds))
    for name,frame in outputs.items():frame.to_csv(out/(name+'.csv'),index=False)
    report=dict(scope='Exploratory completed eight-population screen. Repeat on final 100-population outputs after numerical review.',
        day_patient_counts={str(day):int(g.sample_index.nunique()) for day,g in panel.groupby('day')},
        populations=sorted(map(int,panel.population_id.unique())),n_interventions=len(CASES),
        benefit_definition='Positive percentage means fewer live cancer cells than matched original Cy+GVAX.',
        thresholds='0/1/5/10 percent are descriptive sensitivity cutoffs, not clinical response definitions.',
        controls='Validated numerical subset, common patients across all eight interventions, same treatment background and horizon.',
        comparisons_are_not_dose_equivalent=True,baseline_associations_are_descriptive=True,input_sha256=hashes,
        analysis_source_sha256=shared.sha256(Path(__file__)),
        undefined_percentage_rows_by_day={str(day):len(g) for day,g in excluded.groupby('day')},
        sensitivity_policy='Compare absolute cell reductions and partial rank correlations conditional on matched control cancer burden. Conditioning on this post-treatment control is a descriptive common-control check, not a causal adjustment or a baseline predictor.')
    (out/'manifest.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    plot(pair_summary,magnitudes,out)
    write_review(pair_summary,feature_summary,magnitudes,report,out)
    print(json.dumps(report,indent=2))


def plot(correlations,magnitudes,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    labels=['Nivolumab','Collagen','CXCL12','Collagen + CXCL12','Toward iCAF','Toward myCAF','Less macrophage recruitment','More M1 transition']
    fig,ax=plt.subplots(figsize=(10,8),layout='constrained');matrix=np.eye(len(CASES));names=list(CASES)
    for r in correlations[correlations.day==90].itertuples():
        a,b=names.index(r.intervention_a),names.index(r.intervention_b);matrix[a,b]=matrix[b,a]=r.median_rho
    im=ax.imshow(matrix,vmin=-1,vmax=1,cmap='RdBu_r')
    ax.set(xticks=range(len(names)),yticks=range(len(names)),xticklabels=labels,yticklabels=labels,
        title='Day 90: do the same patients respond?\nMedian within-population Spearman correlation across eight fitted populations')
    plt.setp(ax.get_xticklabels(),rotation=45,ha='right')
    for i in range(len(names)):
        for j in range(len(names)):ax.text(j,i,f'{matrix[i,j]:.2f}',ha='center',va='center',color='white' if abs(matrix[i,j])>.65 else 'black',fontsize=9)
    fig.colorbar(im,ax=ax,label='Response correlation');fig.savefig(out/'response_correlations_day90.png',dpi=180);plt.close(fig)


def write_review(pairs,features,effects,report,out):
    lines=['# Which modeled patients benefit from which intervention?','',
        f"Initial exploratory screen: {report['day_patient_counts']['21']} common validated patients at day 21 and {report['day_patient_counts']['90']} at day 90, across eight posterior populations and eight interventions. Four additional day-90 patients have undefined cancer percentages below the one-cell control floor and are recorded separately.",
        '','Positive effects mean fewer cancer cells versus the same original Cy+GVAX control. Intervention strengths differ. This analysis compares response patterns, not optimal treatments.','',
        '## Day-90 response overlap','',
        '| Pair | Median within-population rho | Population range q10–q90 | Positive / negative populations |',
        '| --- | ---: | ---: | ---: |']
    for r in pairs[pairs.day==90].sort_values('median_rho',ascending=False).itertuples():
        lines.append(f'| {r.intervention_a} / {r.intervention_b} | {r.median_rho:.3f} | {r.q10_rho:.3f} to {r.q90_rho:.3f} | {r.n_positive} / {r.n_negative} |')
    lines+=['','## Baseline associations to examine','',
        'Ranked by absolute median within-population association. These were screened together and have not undergone independent validation. Between-population associations are saved separately.','',
        '| Intervention | Starting feature | Median rho | Positive / negative populations |','| --- | --- | ---: | ---: |']
    f=features[features.day==90].copy();f['strength']=f.median_rho.abs()
    for r in f.sort_values('strength',ascending=False).head(20).itertuples():
        lines.append(f'| {r.intervention} | {r.baseline_feature} | {r.median_rho:.3f} | {r.n_positive} / {r.n_negative} |')
    lines+=['','## Next check','',
        'Repeat the prespecified response comparisons on the final 100-population results, including within-population associations and numerical sensitivities. Check effect magnitudes alongside rank correlations and descriptive response thresholds. Use independent posterior populations for any predictive follow-up.','']
    (out/'REVIEW.md').write_text('\n'.join(lines))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--confirmation-root',type=Path,default=shared.ROOT/'paper/analysis/confirmation')
    p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();analyze(args.confirmation_root,args.output_dir)


if __name__=='__main__':main()
