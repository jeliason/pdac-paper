"""Test exhaustion turnover and the limits of fixed marker-to-state mappings.

Native-parameter interventions start from the same original diagnosis state.
All changed-rate settings are applied in both arms before comparing nivolumab
with GVAX+Cy. No parameter refit or biological marker equivalence is assumed.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'tmp/cache'))
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.nivolumab_exhaustion_diagnostics import SCENARIOS
from paper.analysis.baseline_response_analysis import load_analysis_frame

OUT=Path(__file__).resolve().parent
DATA=ROOT/'tmp/exhaustion_turnover'
CASES={'original':(None,1.),'reinvigoration_half':('k_reinvig',.5),'reinvigoration_double':('k_reinvig',2.),
       'terminal_death_half':('k_CD8_exh_death',.5),'terminal_death_double':('k_CD8_exh_death',2.),
       'progenitor_differentiation_half':('k_pex_diff',.5),'progenitor_differentiation_double':('k_pex_diff',2.)}
ENDPOINTS=('functional_cd8','progenitor_cd8','terminal_cd8','total_cd8','treg','cd8_fraction','cd8_treg','exhausted_fraction')


def quantiles(values):
    values=np.asarray(values,float)
    if not np.isfinite(values).all():raise ValueError('nonfinite diagnostics')
    return dict(zip(('q10','median','q90'),np.quantile(values,[.1,.5,.9]).tolist()))


def original_cohort_survival(start_count,death_rate,duration):
    if start_count<0 or death_rate<0 or duration<0:raise ValueError('nonnegative cohort, rate and duration required')
    return start_count*np.exp(-death_rate*duration)


def fixed_mapping_ratio_bounds(control_fractions,treated_fractions):
    a,b=np.asarray(control_fractions,float),np.asarray(treated_fractions,float)
    if a.shape!=b.shape or a.ndim!=2 or a.shape[1]!=3 or not np.isfinite(a).all() or not np.isfinite(b).all() or (a<=0).any() or (b<=0).any():
        raise ValueError('positive paired E/P/X fractions required')
    if not np.allclose(a.sum(axis=1),1) or not np.allclose(b.sum(axis=1),1):raise ValueError('CD8-state fractions must sum to one')
    ratios=b/a
    return ratios.min(axis=1),ratios.max(axis=1)


def mapping_diagnostic():
    frame,provenance=load_analysis_frame()
    fractions={}
    for arm in SCENARIOS:
        p=frame[f'progenitor_exhausted_fraction_of_cd8__{arm}'].to_numpy(float)
        x=frame[f'terminally_exhausted_fraction_of_cd8__{arm}'].to_numpy(float)
        fractions[arm]=np.column_stack((1-p-x,p,x))
    lower,upper=fixed_mapping_ratio_bounds(fractions['gvax'],fractions['nivo'])
    # A nonnegative fixed-weight marker ratio is a convex combination of the
    # component ratios (weights proportional to control-state contributions).
    # Per-patient extrema even allow different weights in each patient, so the
    # lower bound is deliberately more permissive than one shared observation map.
    frame=frame.assign(lower=lower,upper=upper)
    rows=[]
    for dedup in (False,True):
        subset=frame.drop_duplicates(['population_id','sample_index']) if dedup else frame
        for population_id,g in subset.groupby('population_id'):
            rows.append({'population_id':population_id,'deduplicated':dedup,'n_patients':len(g),
                         'median_permissive_lower_ratio':float(g.lower.median()),
                         'median_permissive_upper_ratio':float(g.upper.median()),
                         'fraction_allowing_20pct_marker_decrease':float((g.lower<=.8).mean()),
                         'fraction_allowing_50pct_marker_decrease':float((g.lower<=.5).mean())})
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'exhaustion_marker_mapping_bounds.csv',index=False)
    summary={str(dedup):{key:dict(zip(('q05','median','q95'),np.quantile(g[key],[.05,.5,.95]).tolist()))
                       for key in g if key not in ('population_id','deduplicated','n_patients')}
             for dedup,g in result.groupby('deduplicated')}
    return summary,provenance


def branch(params,xml,snapshot,original_hash,snapshot_hash,output,arm,expected_initial):
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash) or shared.sha256(snapshot)!=snapshot_hash:
        raise ValueError('original diagnosis-state provenance mismatch')
    # The XML intentionally differs for changed-rate cases. Verify the original
    # snapshot binding explicitly and record both hashes; never retag snapshots.
    command=[str(shared.BINARY),'--param',str(xml),'--initial-state',str(snapshot),
             '--binary-out',str(output.with_suffix('.bin')),'--species-out',str(output.with_suffix('.species.txt')),
             '--compartments-out',str(output.with_suffix('.comps.txt')),'--rules-out',str(output.with_suffix('.rules.txt')),
             '--t-end-days','21','--min-cadence-hours','6','--scenario',str(SCENARIOS[arm]),'--drug-metadata',str(shared.DRUGS)]
    process=subprocess.run(command,capture_output=True,text=True,timeout=180)
    output.with_suffix('.log').write_text(process.stdout+process.stderr)
    if process.returncode:raise RuntimeError(process.stderr[-1200:])
    trajectory,header=shared.read_binary_trajectory(output.with_suffix('.bin'))
    species=output.with_suffix('.species.txt').read_text().splitlines()
    names=species+output.with_suffix('.comps.txt').read_text().splitlines()+output.with_suffix('.rules.txt').read_text().splitlines()
    if trajectory.shape[1]!=len(names) or not np.isfinite(trajectory).all():raise ValueError('invalid trajectory')
    if abs(header.time_days[0])>1e-9 or abs(header.time_days[-1]-21)>1e-8:raise ValueError('expected exact day21 endpoint')
    initial=trajectory[0,:len(species)]
    if expected_initial is not None and not np.array_equal(initial,expected_initial):raise ValueError('initial species changed')
    defaults=shared.CppRunner(shared.BINARY,shared.TEMPLATE).template_defaults
    values=shared.derived_trajectories(trajectory,names,params,defaults)
    if values['pex_available'].min() < -1e-5:raise ValueError('negative progenitor gate')
    values['exhausted_fraction']=(values['progenitor_cd8']+values['terminal_cd8'])/values['total_cd8']*values['cd8_fraction']
    return values,trajectory,names,header,initial


def turnover_budget(params,trajectory,names,time):
    get=lambda key:trajectory[:,names.index(key)]
    at=lambda values,day:float(np.interp(day,time,values))
    e,p,x,c,v=(get(k) for k in ('V_T.CD8','V_T.CD8_pex','V_T.CD8_exh','C_total','V_T'))
    phi=get('phi_aPD1_C1');h=get('H_PD1_C1');gate=1-p/(params['rho_pex_max']*v+1)
    flows={'antigen_inflow':params['k_CD8_basal_exh']*e*c/(c+params['K_C_exh']+1)*(1-h)*gate,
           'pd1_inflow':params['k_C_CD8_exh']*e*c/(c+e+1)*h*gate,
           'treg_inflow':params['k_Treg_CD8_exh']*e*get('Tregs_')/(e+get('Tregs_')+1)*gate*get('H_IL10_Treg'),
           'stiffness_inflow':params['k_stiff_CD8_exh']*e*get('H_stiff_Texh')*gate,
           'differentiation':params['k_pex_diff']*p,'progenitor_death':params['k_pex_death']*p,
           'reflux':params['k_pex_reflux']*p,'reinvigoration':params['k_reinvig']*p*phi,
           'antigen_clearance_to_terminal':params['k_cell_clear']*e*params['K_C2_recruit']/(c*c+params['K_C2_recruit']),
           'terminal_death':params['k_CD8_exh_death']*x}
    grid=np.r_[6.,time[(time>6)&(time<21)],21.]
    integral=lambda values:float(np.trapezoid(np.interp(grid,time,values),grid))
    total_exit=params['k_pex_diff']+params['k_pex_death']+params['k_pex_reflux']+params['k_reinvig']*at(phi,21)
    terminal_survivors=original_cohort_survival(at(x,6),params['k_CD8_exh_death'],15)
    result={'terminal_half_life_days':float(np.log(2)/params['k_CD8_exh_death']),
            'fraction_day6_terminal_cohort_surviving_to_day21':float(np.exp(-15*params['k_CD8_exh_death'])),
            'day21_terminal_fraction_from_day6_cohort':terminal_survivors/at(x,21),
            'progenitor_exit_half_time_days_at_day21':float(np.log(2)/total_exit),
            'reinvigoration_share_of_progenitor_exit_at_day21':params['k_reinvig']*at(phi,21)/total_exit,
            'available_progenitor_niche_day6':at(gate,6),'available_progenitor_niche_day21':at(gate,21),
            'day21_progenitor_fraction_of_exhausted':at(p,21)/(at(p,21)+at(x,21))}
    result.update({f'integrated_{key}_cells_day6_21':integral(value) for key,value in flows.items()})
    result['integrated_total_progenitor_inflow_cells_day6_21']=sum(result[f'integrated_{k}_cells_day6_21'] for k in ('antigen_inflow','pd1_inflow','treg_inflow','stiffness_inflow'))
    return result


def run_patient(index,params,manifest_hash):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True);record_path=folder/'record.json'
    if record_path.exists():
        record=json.loads(record_path.read_text())
        if record['manifest_hash']==manifest_hash and record['complete']:return record
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=folder/'diagnosis.qsth'
    shared.CppRunner(shared.BINARY,shared.TEMPLATE,healthy_state_yaml=shared.HEALTHY).dump_evolve_state(params,shared.wire_hash(original_hash),snapshot,folder)
    snapshot_hash=shared.sha256(snapshot);initial=None;rows=[];budgets=[]
    for case,(parameter,factor) in CASES.items():
        altered=dict(params)
        if parameter:altered[parameter]*=factor
        if {k for k in params if params[k]!=altered[k]}!=(set() if parameter is None else {parameter}):raise ValueError('unexpected parameter changes')
        xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(altered))
        for arm in SCENARIOS:
            output=folder/f'{case}__{arm}'
            values,trajectory,names,header,baseline=branch(altered,xml,snapshot,original_hash,snapshot_hash,output,arm,initial)
            if initial is None:initial=baseline.copy()
            row={'sample_index':index,'case':case,'arm':arm,'changed_parameter':parameter or '', 'factor':factor,
                 'initial_species_identical':True,'original_params_sha256':original_hash,'branch_params_sha256':shared.sha256(xml),
                 'snapshot_sha256':snapshot_hash,'trajectory_sha256':shared.sha256(output.with_suffix('.bin'))}
            for key in ENDPOINTS:
                row[f'{key}__day0']=float(values[key][0]);row[f'{key}__day21']=float(values[key][-1])
            rows.append(row)
            budgets.append({'sample_index':index,'case':case,'arm':arm,**turnover_budget(altered,trajectory,names,header.time_days)})
    record={'manifest_hash':manifest_hash,'complete':True,'rows':rows,'budgets':budgets}
    record_path.write_text(json.dumps(record,indent=2)+'\n');return record


def contrasts(frame):
    if frame.duplicated(['sample_index','case','arm']).any():raise ValueError('duplicate branches')
    expected={(int(i),case,arm) for i in frame.sample_index.unique() for case in CASES for arm in SCENARIOS}
    if set(frame[['sample_index','case','arm']].itertuples(index=False,name=None))!=expected:raise ValueError('incomplete paired design')
    p=frame.pivot(index=['sample_index','case'],columns='arm');result=pd.DataFrame(index=p.index)
    for endpoint in ENDPOINTS:
        a,b=p[f'{endpoint}__day21']['gvax'],p[f'{endpoint}__day21']['nivo']
        if (a<=0).any() or (b<=0).any():raise ValueError('positive paired endpoints required')
        result[f'{endpoint}_nivo_log2']=np.log2(b/a)
        result[f'{endpoint}_nivo_difference']=b-a
    original=result.xs('original',level='case')
    for key in list(result):result[key+'_interaction']=result[key].to_numpy()-result.index.get_level_values('sample_index').map(original[key]).to_numpy()
    return result.reset_index()


def summarize(frame,budgets,manifest,indices,mapping,provenance):
    if set(frame.sample_index)!=set(indices) or not frame.initial_species_identical.all():raise ValueError('identity or baseline mismatch')
    reference=pd.read_csv(OUT/'antigen_gate_compensation_endpoints.csv')
    reference=reference[reference.case=='pinned'].set_index(['sample_index','arm'])
    errors=[]
    for _,row in frame[frame.case=='original'].iterrows():
        old=reference.loc[(row.sample_index,row.arm)]
        for key in ENDPOINTS:errors.append(abs(row[f'{key}__day21']/old[f'{key}__day21']-1))
    if max(errors)>1e-8:raise ValueError('original branch reproduction failed')
    for index,g in frame.groupby('sample_index'):
        if g.snapshot_sha256.nunique()!=1 or g.original_params_sha256.nunique()!=1:raise ValueError('unmatched initial-state provenance')
        for key in ENDPOINTS:
            if g[f'{key}__day0'].nunique()!=1:raise ValueError('baseline observable mismatch')
    result=contrasts(frame);result.to_csv(OUT/'exhaustion_turnover_patient_contrasts.csv',index=False)
    summary={case:{key:quantiles(g[key]) for key in result if key not in ('sample_index','case')} for case,g in result.groupby('case')}
    budget_summary={arm:{key:quantiles(g[key]) for key in g if key not in ('sample_index','case','arm')}
                    for arm,g in budgets[budgets.case=='original'].groupby('arm')}
    report={'n_patients':len(indices),'n_successful_branches':len(frame),'scope':'one representative posterior population; central80% ranges describe patients',
            'validation':{'identical_initial_species':True,'maximum_original_endpoint_relative_error':max(errors)},
            'cases':summary,'original_turnover_budgets':budget_summary,'mapping_bounds_across_populations':mapping,
            'mapping_scope':'Paired theoretical bounds for nonnegative, arm-invariant weights on E/P/X among CD8. These are not predictions of PD-1/EOMES staining and do not equate paired patient effects with unpaired clinical cohort means.',
            'population_provenance':provenance,'manifest':manifest,
            'endpoints_sha256':shared.sha256(OUT/'exhaustion_turnover_endpoints.csv'),'budgets_sha256':shared.sha256(OUT/'exhaustion_turnover_budgets.csv')}
    (OUT/'exhaustion_turnover_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    write_review_and_plot(report)
    print(json.dumps({'validation':report['validation'],'budgets':budget_summary,'mapping':mapping},indent=2))


def write_review_and_plot(report):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    labels=['Original','Reinvigoration × 0.5','Reinvigoration × 2','Terminal death × 0.5','Terminal death × 2','P→X differentiation × 0.5','P→X differentiation × 2']
    fig,axes=plt.subplots(1,2,figsize=(12,5),constrained_layout=True)
    for ax,key,title,label in [(axes[0],'exhausted_fraction_nivo_log2','A  Combined exhaustion response','Added-nivolumab log2 exhausted-fraction contrast'),
                              (axes[1],'progenitor_cd8_nivo_log2','B  Progenitor cell-count response','Added-nivolumab log2 progenitor-count contrast')]:
        for y,case in enumerate(CASES):
            q=report['cases'][case][key]
            ax.errorbar(q['median'],y,xerr=[[q['median']-q['q10']],[q['q90']-q['median']]],fmt='o',capsize=3,color='#2166C1')
        ax.set_yticks(range(len(CASES)),labels);ax.invert_yaxis();ax.axvline(0,color='#777777',ls='--',lw=.8)
        ax.set_title(title,loc='left',fontsize=12);ax.set_xlabel(label+'\nMedian and central 80% patient range')
    fig.savefig(OUT/'exhaustion_turnover_sensitivity.png',dpi=200,bbox_inches='tight');plt.close(fig)
    lines=['# Exhaustion turnover and marker mapping diagnostics','',
           f"Same frozen {report['n_patients']} patients; {report['n_successful_branches']} successful branches.",
           'Starting diagnosis states are identical across both arms and all settings.',
           'Half/double changes are applied to both arms after diagnosis, one rate',
           'at a time. The comparison is added nivolumab versus GVAX+Cy at day21.',
           'These are local sensitivity experiments without recalibration.','',
           '| Setting | Median combined-exhaustion change (%) | Median progenitor-count change (%) | Median CD8/Treg change (%) |',
           '| --- | ---: | ---: | ---: |']
    for case,label in zip(CASES,labels):
        q=report['cases'][case]
        values=[100*(2**q[key]['median']-1) for key in ('exhausted_fraction_nivo_log2','progenitor_cd8_nivo_log2','cd8_treg_nivo_log2')]
        lines.append(f'| {label} | {values[0]:+.3f} | {values[1]:+.3f} | {values[2]:+.3f} |')
    lines+=['','## Turnover in original branches','']
    for arm,g in report['original_turnover_budgets'].items():
        for key in ('terminal_half_life_days','fraction_day6_terminal_cohort_surviving_to_day21','day21_terminal_fraction_from_day6_cohort','progenitor_exit_half_time_days_at_day21','reinvigoration_share_of_progenitor_exit_at_day21','available_progenitor_niche_day21'):
            q=g[key];lines.append(f"- {arm}, {key}: {q['median']:.6g} ({q['q10']:.6g}, {q['q90']:.6g}).")
    lines+=['','Terminal survival of the day6 cohort is calculated exactly from its',
            'linear death rate. Its contribution to day21 X divides those surviving',
            'cells by the actual day21 terminal count. Flux integrals are descriptive',
            'trapezoidal approximations on saved rows and do not label individual cells.','',
            '## Fixed marker-mapping bounds','',
            'For nonnegative fixed weights w on E/P/X, the treated/control marker',
            'fraction ratio among CD8 is a convex combination of the three state-',
            'fraction ratios. Its bounds are their minimum and maximum. The per-',
            'patient minimum is deliberately permissive: it even allows different',
            'weights in each patient. It cannot identify an actual PD-1/EOMES map.',
            'Marker expression changes within a modeled state are outside this test.',
            'The trial reports unpaired cohort comparisons, so these paired bounds',
            'must not be interpreted as a direct clinical goodness-of-fit test.','']
    for key,q in report['mapping_bounds_across_populations']['False'].items():
        lines.append(f"- {key}: median {q['median']:.6g}; 90% population range {q['q05']:.6g} to {q['q95']:.6g}.")
    lines+=['','## Validation','',json.dumps(report['validation'],indent=2),'',
            'Reproduce: make paper-exhaustion-turnover','']
    (OUT/'EXHAUSTION_TURNOVER_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());indices=selection['sample_indices'][:args.n]
    if not 1<=args.n<=len(selection['sample_indices']) or args.workers<1:raise ValueError('invalid run size')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('binary or pool differs from selection')
    mapping,provenance=mapping_diagnostic()
    manifest={'script_sha256':shared.sha256(Path(__file__)),'shared_runner_sha256':shared.sha256(Path(shared.__file__)),
              'selection_sha256':shared.sha256(shared.SELECTION),'binary_sha256':shared.sha256(shared.BINARY),
              'theta_sha256':shared.sha256(theta_path),'template_sha256':shared.sha256(shared.TEMPLATE),
              'healthy_sha256':shared.sha256(shared.HEALTHY),'drug_metadata_sha256':shared.sha256(shared.DRUGS),
              'reference_endpoints_sha256':shared.sha256(OUT/'antigen_gate_compensation_endpoints.csv'),
              'scenarios':{arm:shared.sha256(path) for arm,path in SCENARIOS.items()},'cases':CASES,
              'endpoint_day':21,'cadence_hours':6,'restart_policy':'original snapshot binding verified explicitly; altered XMLs separately hashed; no retagging'}
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    theta=pd.read_csv(theta_path).set_index('sample_index').loc[indices];rows=[];budgets=[]
    DATA.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs={executor.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash):i for i in indices}
        for future in as_completed(jobs):
            record=future.result();rows.extend(record['rows']);budgets.extend(record['budgets'])
            print(f'{len(rows)//14}/{len(indices)} patients complete',flush=True)
    frame=pd.DataFrame(rows).sort_values(['sample_index','case','arm']);budget_frame=pd.DataFrame(budgets).sort_values(['sample_index','case','arm'])
    frame.to_csv(OUT/'exhaustion_turnover_endpoints.csv',index=False);budget_frame.to_csv(OUT/'exhaustion_turnover_budgets.csv',index=False)
    summarize(frame,budget_frame,manifest,indices,mapping,provenance)


if __name__=='__main__':main()
