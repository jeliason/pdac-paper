"""Patient-count convergence and descriptive mechanisms of added nivolumab.

Retain posterior populations separately. Compare nested samples, both current
and earlier numerical flags, and completed dense branches. Flux differences
are accounting decompositions of paired trajectories, not isolated causal effects.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.confirmation import reproduce_mechanisms as runner
from paper.analysis.experiments.nivolumab import pex_space_diagnostic as pex
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.baseline_response_analysis import load_analysis_frame, FEATURES
from paper.analysis.confirmation.summarize_mechanism_confirmation import validated_effects

FLUXES=('cancer_proliferation','natural_death','cd8_killing','macrophage_killing','reinvigoration','pex_inflow',
        'effector_basal_growth','effector_vaccine_growth','effector_entry','progenitor_reflux')
AVERAGES=('functional_cd8','progenitor_cd8','total_cd8','pd1_killing_access','cd8_kill_rate_per_cancer',
          'cd8_cancer_access','myeloid_killing_access','antibody_occupancy')


def trajectory_metrics(row,params,work):
    prefix=work/row.prefix
    record=json.loads(prefix.with_suffix('.json').read_text())
    if runner.archive_hashes(prefix)!=record['archive_hashes']:raise ValueError('trajectory cache hash changed')
    raw,h,names,_=runner.read_saved(prefix);t=h.time_days
    snapshot=prefix.parent/'diagnosis.qsth'
    absolute=(t+shared.QsthHeader.parse(snapshot).t_diagnosis_days)*86400
    v,_=pex.derive(raw,names,params,absolute)
    out=dict(population_id=int(row.population_id),sample_index=int(row.sample_index),day=int(row.day),arm=row.arm,
             initial_cancer=float(v['cancer_cells'][0]),initial_functional_cd8=float(v['functional_cd8'][0]))
    for key in ('progenitor_cd8','total_cd8','treg','tumor_volume_ml','pd1_killing_access','cancer_capacity'):
        out['initial_'+key]=float(v[key][0])
    for key in ('k_C1_growth','rho_pex_max','k_reinvig','k_C_CD8_exh','k_CD8_basal_exh','k_M1_phago','rho_CD8_max'):
        out['parameter_'+key]=float(params.get(key,followup.DEFAULTS.get(key)))
    for key in FLUXES:out['integrated_'+key]=float(np.trapezoid(v[key],t))
    for key in AVERAGES:out['mean_'+key]=float(np.trapezoid(v[key],t)/t[-1])
    out['terminal_cancer']=float(v['cancer_cells'][-1])
    return out


def pair_metrics(frame):
    rows=[]
    for (pop,index,day),group in frame.groupby(['population_id','sample_index','day']):
        p=group.set_index('arm')
        if set(p.index)!={'gvax','nivo'} or len(p)!=2:continue
        a,b=p.loc['gvax'],p.loc['nivo'];scale=a.initial_cancer
        out=dict(population_id=pop,sample_index=index,day=day)
        for key in a.index:
            if key.startswith(('initial_','parameter_')):out[key]=float(a[key])
        for key in AVERAGES:
            out['mean_'+key+'_change_pct']=100*(b['mean_'+key]/a['mean_'+key]-1) if a['mean_'+key]>1e-15 else None
            out['mean_'+key+'_difference']=b['mean_'+key]-a['mean_'+key]
        for key in FLUXES:
            out['extra_'+key+'_pct_initial_cancer']=100*(b['integrated_'+key]-a['integrated_'+key])/scale
        out['net_cancer_difference_pct_initial']=100*(b.terminal_cancer-a.terminal_cancer)/scale
        out['budget_difference_pct_initial']=out['extra_cancer_proliferation_pct_initial_cancer']-sum(out['extra_'+k+'_pct_initial_cancer'] for k in ('natural_death','cd8_killing','macrophage_killing'))
        out['budget_difference_residual_pct_initial']=out['net_cancer_difference_pct_initial']-out['budget_difference_pct_initial']
        for arm,current in [('gvax',a),('nivo',b)]:
            inputs=sum(current['integrated_'+k] for k in ('effector_basal_growth','effector_vaccine_growth','effector_entry','progenitor_reflux','reinvigoration'))
            out[arm+'_reinvigoration_share_functional_inputs_pct']=100*current.integrated_reinvigoration/inputs
        rows.append(out)
    return pd.DataFrame(rows)


def nested_summary(effects,selection,good_ids,prior_bad):
    rows=[]
    for pop in selection['populations']:
        ids=[p['sample_index'] for p in pop['patients']]
        for n in selection['protocol']['nested_patient_counts']:
            for policy in ('diagnostic_complete','current_controls','current_and_prior_controls'):
                subset=effects[(effects.population_id==pop['population_id'])&effects.sample_index.isin(ids[:n])]
                if policy!='diagnostic_complete':subset=subset[subset.sample_index.isin(good_ids)]
                if policy=='current_and_prior_controls':subset=subset[~subset.sample_index.isin(prior_bad)]
                for day,group in subset.groupby('day'):
                    values=group.cancer_cells_change_pct.to_numpy(dtype=float);defined=np.isfinite(values)
                    values=values[defined];weights=group.assignment_multiplicity.to_numpy(dtype=int)[defined]
                    q=followup.quantiles(values) if len(values) else dict(q10=None,median=None,q90=None)
                    rows.append(dict(population_id=pop['population_id'],n_requested=n,quality_policy=policy,day=day,
                                     n_complete=len(group),n_defined=len(values),**q,
                                     weighted_median=float(np.median(np.repeat(values,weights))) if len(values) else None,
                                     fraction_reduced_20pct=float(np.mean(values<=-20)) if len(values) else None))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--selection',type=Path,required=True);p.add_argument('--results',type=Path,required=True)
    p.add_argument('--work-dir',type=Path,required=True);p.add_argument('--prior-quality',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();selection=json.loads(args.selection.read_text());out=args.results
    rows=pd.read_csv(out/'endpoints.csv');controls=pd.read_csv(out/'numerical_controls.csv')
    full=pd.read_csv(out/'paired_effects.csv');dense=pd.read_csv(out/'paired_effects_diagnostic_complete.csv')
    comparison='original:nivo_vs_original:gvax';full=full[full.comparison==comparison];dense=dense[dense.comparison==comparison]
    valid,_=validated_effects(full,controls);good=set(map(int,valid.sample_index.unique()))
    prior=json.loads(args.prior_quality.read_text());prior_bad={int(pair[1]) for pair in prior['numerical_tolerance_failed_patients']}
    # Prior incomplete-design patients are excluded by current successful-design membership.
    nested=nested_summary(dense,selection,good,prior_bad);nested.to_csv(out/'nested_patient_convergence.csv',index=False)
    baseline,provenance=load_analysis_frame()
    baseline=baseline.drop_duplicates(['population_id','sample_index']).set_index(['population_id','sample_index'])
    selected_ids={int(p['sample_index']) for pop in selection['populations'] for p in pop['patients']}
    theta=pd.read_csv(runner.INPUTS['theta']).set_index('sample_index')
    native=rows[(rows.case=='original')&rows.sample_index.isin(selected_ids)]
    metrics_path=out/'trajectory_metrics.csv';cache_path=out/'trajectory_metrics_manifest.json'
    fingerprint=runner.digest(dict(script=shared.sha256(Path(__file__)),endpoints=shared.sha256(out/'endpoints.csv'),
        theta=shared.sha256(runner.INPUTS['theta']),helpers={name:shared.sha256(Path(module.__file__)) for name,module in [('runner',runner),('pex',pex),('followup',followup),('shared',shared)]}))
    if cache_path.exists() and json.loads(cache_path.read_text()).get('fingerprint')==fingerprint and metrics_path.exists():
        metadata=json.loads(cache_path.read_text())
        if shared.sha256(metrics_path)!=metadata['metrics_sha256']:raise ValueError('metrics cache changed')
        metrics=pd.read_csv(metrics_path)
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            jobs=[pool.submit(trajectory_metrics,row,theta.loc[row.sample_index].to_dict(),args.work_dir) for row in native.itertuples()]
            output=[]
            for number,job in enumerate(jobs,1):
                output.append(job.result())
                if number%200==0:print(f'{number}/{len(jobs)} trajectories analyzed',flush=True)
        metrics=pd.DataFrame(output);metrics.to_csv(metrics_path,index=False)
        runner.write_json(cache_path,dict(fingerprint=fingerprint,metrics_sha256=shared.sha256(metrics_path)))
    paired=pair_metrics(metrics)
    paired=paired.merge(dense[['population_id','sample_index','day','cancer_cells_change_pct','assignment_multiplicity']],on=['population_id','sample_index','day'],how='left',validate='one_to_one')
    paired['passes_current_and_prior_controls']=paired.sample_index.isin(good-prior_bad)
    paired.to_csv(out/'paired_trajectory_metrics.csv',index=False)
    summaries=[]
    for (pop,day),group in paired[paired.passes_current_and_prior_controls].groupby(['population_id','day']):
        item=dict(population_id=int(pop),day=int(day),n_patients=len(group))
        for key in paired.select_dtypes(include='number').columns:
            if key not in ('population_id','sample_index','day'):item[key]=float(group[key].median())
        b=baseline.loc[[(int(pop),int(i)) for i in group.sample_index]]
        for feature in FEATURES:item['baseline_'+feature]=float(b['baseline__'+feature].median())
        summaries.append(item)
    pd.DataFrame(summaries).to_csv(out/'population_mechanism_summary.csv',index=False)
    runner.write_json(out/'followup_manifest.json',dict(selection_sha256=shared.sha256(args.selection),script_sha256=shared.sha256(Path(__file__)),
        endpoints_sha256=shared.sha256(out/'endpoints.csv'),prior_quality_sha256=shared.sha256(args.prior_quality),baseline_provenance=provenance,
        interpretation='Descriptive paired trajectory accounting and baseline comparisons. Population summaries are separate. Do not infer isolated causal mediation from evolving flux differences.'))
    print(out/'nested_patient_convergence.csv')


if __name__=='__main__':main()
