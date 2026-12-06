"""Test P self-renewal and effective external replenishment separately.

Same diagnosis states. Source activation begins after diagnosis. Capacity
1x/25x, two strengths per mechanism, Cy+GVAX +/- nivolumab, exact days 21/90.
No E debit for new P cells. External supply is effective, without an explicit
lymph-node pool or donor depletion. Rates are structural screens, not fitted.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from paper.analysis.experiments.nivolumab import pex_space_diagnostic as pex
from paper.analysis.experiments.nivolumab import progenitor_supply_experiment as supply
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_pex_source_runner import build,BUILD
OUT=shared.ROOT/'paper/analysis';DATA=shared.ROOT/'tmp/progenitor_source_experiment'
DAYS=(21,90);ARMS=pex.ARMS
CASES={}
for capacity in (1.,25.):
    tag=f'cap{int(capacity)}'
    CASES[tag+'_control']=(capacity,'off',0.)
    CASES[tag+'_rebuilt']=(capacity,'off',0.)
    for mode,multipliers in [('renewal',(1.,2.)),('inflow',(1.,4.))]:
        for multiplier in multipliers:CASES[tag+'_'+mode+str(int(multiplier))]=(capacity,mode,multiplier)
MEASURES=supply.MEASURES+('new_progenitor_source','source_rate_day','progenitor_selfrenewal','progenitor_external_inflow')


def source_flux(progenitors,capacity,mode,rate):
    if mode not in ('off','renewal','inflow') or rate<0 or np.any(np.asarray(capacity)<=0):raise ValueError('invalid progenitor source')
    if mode=='off':return np.zeros_like(progenitors)
    return rate*(np.maximum(progenitors,0) if mode=='renewal' else capacity)*np.maximum(0,1-progenitors/capacity)


def derive(raw,names,params,absolute,mode,rate):
    v,error=pex.derive(raw,names,params,absolute)
    capacity=params['rho_pex_max']*v['tumor_volume_ml']+1
    added=source_flux(v['progenitor_cd8'],capacity,mode,rate)
    v['progenitor_net']=v['progenitor_net']+added
    v.update(new_progenitor_source=added,source_rate_day=np.full_like(added,rate),
       progenitor_selfrenewal=added if mode=='renewal' else np.zeros_like(added),
       progenitor_external_inflow=added if mode=='inflow' else np.zeros_like(added))
    return v,error


def lineage_budgets(t,v):
    # Existing E and X equations are unchanged. The added source enters only P.
    p=v['progenitor_cd8'];gross=sum(np.trapezoid(abs(v[k]),t) for k in ('pex_inflow','new_progenitor_source','progenitor_differentiation','progenitor_death','progenitor_reflux','reinvigoration'))
    result=pex.lineage_budgets(t,v)
    result['progenitor_balance_relative_residual']=float(abs(p[-1]-p[0]-np.trapezoid(v['progenitor_net'],t))/max(abs(p[0]),abs(p[-1]),gross,1.))
    return result


def run_branch(binary,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,mode,rate,cadence):
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash) or shared.sha256(snapshot)!=snapshot_hash:raise ValueError('original snapshot binding failed')
    env=dict(os.environ)
    for key in (pex.ENV,'PDAC_PEX_SOURCE_MODE','PDAC_PEX_SOURCE_RATE_DAY'):env.pop(key,None)
    if mode!='off':env.update(PDAC_PEX_SOURCE_MODE=mode,PDAC_PEX_SOURCE_RATE_DAY=f'{rate:.17g}')
    cmd=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),
      '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
      '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
      '--t-end-days',str(day),'--min-cadence-hours',str(cadence),'--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
    process=subprocess.run(cmd,capture_output=True,text=True,timeout=300,env=env)
    prefix.with_suffix('.log').write_text(process.stdout+process.stderr)
    if process.returncode:raise RuntimeError(process.stderr[-1000:])


def run_patient(index,params,manifest_hash,binary,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True);record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old.get('manifest_hash')==manifest_hash and old.get('complete'):
            if any(shared.sha256(Path(r['prefix']).with_suffix('.bin'))!=r['trajectory_sha256'] for r in old['rows']):raise ValueError('cached trajectory changed')
            return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE);original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=followup.DATA/str(index)/'diagnosis.qsth';sh=shared.QsthHeader.parse(snapshot);snapshot_hash=shared.sha256(snapshot)
    if sh.params_hash!=shared.wire_hash(original_hash):raise ValueError('snapshot binding failed')
    turnover=sum(params[k] for k in ('k_pex_diff','k_pex_death','k_pex_reflux'))
    rows=[];initial=None
    for case,(capacity,mode,multiplier) in CASES.items():
        altered=supply.intervention(params,capacity);rate=multiplier*turnover
        xml=folder/f'cap{int(capacity)}.xml';xml.write_bytes(renderer.render(altered));xml_hash=shared.sha256(xml)
        for day in DAYS:
            for arm in ARMS:
                reuse=case.endswith('_control')
                ref=reference.loc[(index,'original' if capacity==1 else 'capacity_25x',day,arm)] if reuse else None
                prefix=Path(ref.prefix) if reuse else folder/f'{case}__{arm}_day{day}'
                if reuse and (ref.branch_xml_sha256!=xml_hash or ref.snapshot_sha256!=snapshot_hash or shared.sha256(prefix.with_suffix('.bin'))!=ref.trajectory_sha256):raise ValueError('reference provenance mismatch')
                cadence=.05
                for attempt in range(2):
                    if not reuse:run_branch(binary,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,mode,rate,cadence)
                    raw,header,names,ns=followup.read_branch(prefix);t=header.time_days
                    if abs(t[0])>1e-9 or abs(t[-1]-day)>1e-7:raise ValueError('wrong exact horizon')
                    if initial is None:initial=raw[0,:ns].copy()
                    if not np.array_equal(initial,raw[0,:ns]):raise ValueError('diagnosis species changed')
                    v,error=derive(raw,names,altered,(t+sh.t_diagnosis_days)*86400,mode,rate)
                    budget=followup.integrate_budget(t,v['cancer_cells'],v);lineage=lineage_budgets(t,v)
                    if max(budget['cancer_balance_relative_residual'],*lineage.values())<followup.BUDGET_TOLERANCE:break
                    if reuse or attempt:raise ValueError(f'budget failed {budget} {lineage}')
                    cadence=1e-6
                if not all(np.isfinite(x).all() for x in v.values()):raise ValueError('nonfinite output')
                if v['natural_space'].min() < -1e-5:raise ValueError('native progenitor space became negative')
                r=dict(sample_index=index,case=case,capacity_factor=capacity,mode=mode,rate_multiplier=multiplier,turnover_day=turnover,
                  arm=arm,day=day,reused_reference=reuse,prefix=str(prefix),source_rate_day=rate,
                  original_xml_sha256=original_hash,branch_xml_sha256=xml_hash,snapshot_sha256=snapshot_hash,
                  trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),initial_species_identical=True,
                  native_death_flux_relative_error=error,minimum_available_space=float(v['natural_space'].min()),**budget,**lineage)
                for k in MEASURES:r[k]=float(v[k][-1]);r[k+'__day6']=float(np.interp(6,t,v[k]));r[k+'__diagnosis']=float(v[k][0])
                grid=np.r_[6.,t[(t>6)&(t<day)],float(day)]
                for k in ('new_progenitor_source','reinvigoration','pex_inflow','functional_cd8','cd8_killing'):
                    r['integrated_'+k+'_day6_end']=float(np.trapezoid(np.interp(grid,t,v[k]),grid))
                rows.append(r)
    r=dict(manifest_hash=manifest_hash,complete=len(rows)==len(CASES)*len(ARMS)*len(DAYS),rows=rows)
    record_path.write_text(json.dumps(r,indent=2)+'\n');return r


def compare(frame):
    if frame.duplicated(['sample_index','case','arm','day']).any():raise ValueError('duplicate branch')
    effects=[];nivo=[];controls=[]
    endpoints=('functional_cd8','progenitor_cd8','terminal_cd8','combined_exhausted','cancer_cells','cd8_killing','cd8_kill_rate_per_cancer')
    for (index,day),g in frame.groupby(['sample_index','day']):
        p=g.set_index(['case','arm'])
        if set(p.index)!={(case,arm) for case in CASES for arm in ARMS}:raise ValueError('incomplete paired design')
        for case,(capacity,mode,_) in CASES.items():
            base=f'cap{int(capacity)}_control'
            for arm in ARMS:
                a,b,original=p.loc[(case,arm)],p.loc[(base,arm)],p.loc[('cap1_control',arm)]
                if case.endswith('_rebuilt'):
                    controls.append(dict(sample_index=index,day=day,case=case,arm=arm,
                      maximum_population_relative_error=max(abs(a[k]/b[k]-1) for k in endpoints)))
                row=dict(sample_index=index,day=int(day),case=case,capacity_factor=capacity,mode=mode,arm=arm)
                for k in endpoints:
                    row[k+'_change_vs_capacity_pct']=barrier.relative_change(a[k],b[k])
                    row[k+'_change_vs_original_pct']=barrier.relative_change(a[k],original[k])
                row['day6_progenitor_fold_vs_original']=a.progenitor_cd8__day6/original.progenitor_cd8__day6
                row['day6_functional_change_vs_original_pct']=barrier.relative_change(a.functional_cd8__day6,original.functional_cd8__day6)
                row['day6_progenitor_fraction_cd8_pct']=100*a.progenitor_cd8__day6/a.total_cd8__day6
                row['at_least_20pct_less_cancer_vs_original']=bool(a.cancer_cells<=.8*original.cancer_cells)
                effects.append(row)
            a,b=p.loc[(case,'gvax')],p.loc[(case,'nivo')]
            a0,b0=p.loc[('cap1_control','gvax')],p.loc[('cap1_control','nivo')]
            row=dict(sample_index=index,day=int(day),case=case,capacity_factor=capacity,mode=mode)
            for k in ('functional_cd8','progenitor_cd8','combined_exhausted','cancer_cells'):
                row[k+'_nivo_change_pct']=barrier.relative_change(b[k],a[k])
                row[k+'_nivo_effect_change_pp']=barrier.relative_change(b[k],a[k])-barrier.relative_change(b0[k],a0[k])
            nivo.append(row)
    return pd.DataFrame(effects),pd.DataFrame(nivo),pd.DataFrame(controls)


def summarize(frame,manifest):
    effects,nivo,controls=compare(frame)
    for name,data in [('effects',effects),('nivo_effects',nivo),('controls',controls)]:data.to_csv(OUT/f'progenitor_source_{name}.csv',index=False)
    if controls.maximum_population_relative_error.max()>.001:raise ValueError('source-off rebuild control failed')
    summaries={};nsummaries={}
    for (case,arm,day),g in effects.groupby(['case','arm','day']):
        summaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k.endswith(('_pct','_fold','_original')) and k!='at_least_20pct_less_cancer_vs_original'}
        summaries[case][arm][str(day)]['n_at_least_20pct_less_cancer']=int(g.at_least_20pct_less_cancer_vs_original.sum())
    for (case,day),g in nivo.groupby(['case','day']):nsummaries.setdefault(case,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k.endswith(('_pct','_pp'))}
    report=dict(n_patients=int(frame.sample_index.nunique()),n_successful_branches=len(frame),n_new_branches=int((~frame.reused_reference).sum()),n_reused_branches=int(frame.reused_reference.sum()),
      scope='Structural sensitivity in 60 frozen patients from low-progenitor posterior population 60. Source rates are not calibrated. External source represents an unmodeled reservoir without donor dynamics.',
      manifest=manifest,validation=dict(identical_starting_species=bool(frame.initial_species_identical.all()),maximum_rebuilt_control_relative_error=float(controls.maximum_population_relative_error.max()),
        minimum_available_space=float(frame.minimum_available_space.min()),**{'maximum_'+k:float(frame[k].max()) for k in frame if k.endswith(('relative_residual','relative_error'))}),
      effects=summaries,nivo_effects=nsummaries,endpoints_sha256=shared.sha256(OUT/'progenitor_source_endpoints.csv'))
    (OUT/'progenitor_source_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');write_review(report);plot(effects,nivo)
    print(json.dumps({'branches':len(frame),'validation':report['validation']},indent=2))


def write_review(report):
    lines=['# Independent progenitor renewal and replenishment','',
      'Test the two mechanisms separately at original and 25× progenitor density limits. Activation begins after the same original diagnosis snapshot. Both Cy+GVAX and added nivolumab are run at exact days 21 and 90.',
      '', 'Let P be progenitor count, K the current volume-dependent capacity, g=max(0,1-P/K), and lambda the original non-drug exit rate k_pex_diff+k_pex_death+k_pex_reflux.',
      '- Renewal: source = r × P × g, with r=lambda or 2lambda per day.',
      '- Effective external replenishment: source = q × K × g, with q=lambda or 4lambda per day.',
      '- New cells enter only P. They are not removed from the tumor functional pool. The external source represents an unmodeled lymphoid reservoir and does not model donor depletion or transport.',
      '- These rates screen structural dependence. They are not fitted PDAC rates or drug doses. Native exhaustion routes and their capacity regulation remain active.',
      '', f"{report['n_patients']} patients, {report['n_successful_branches']} branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused). Source-off rebuilt controls test the isolated executable at both capacities.",
      '', '| Setting | Day | Progenitor fold at day 6 | Functional change at day 6 % | Net cancer vs original nivolumab % | Cancer vs matched capacity-only % | Added nivolumab cancer % | ≥20% net cancer reduction |',
      '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case in CASES:
        if case.endswith('_rebuilt'):continue
        for day in DAYS:
            e=report['effects'][case]['nivo'][str(day)];n=report['nivo_effects'][case][str(day)]
            vals=[e[k]['median'] for k in ('day6_progenitor_fold_vs_original','day6_functional_change_vs_original_pct','cancer_cells_change_vs_original_pct','cancer_cells_change_vs_capacity_pct')]+[n['cancer_cells_nivo_change_pct']['median']]
            lines.append(f'| {case} | {day} | '+' | '.join(f'{v:+.3f}' for v in vals)+f" | {e['n_at_least_20pct_less_cancer']}/{report['n_patients']} |")
    lines+=['','## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
      'The source is injected only into the P equation, with native cell/day to SI conversion. Python flux reconstruction adds the same source to the P balance and leaves E/X unchanged. Population and cancer budgets include the added cells. All full starting diagnosis states, original snapshot bindings, XML and trajectory hashes are checked. Production sources and binary are unchanged.',
      '', 'The native model still represents nivolumab as a P-to-functional transition. These tests do not add treatment-induced progenitor proliferation, an intermediate effector-like state, or an explicit lymph-node reservoir. They test two missing supply processes in isolation.',
      '', 'Reproduce: `make paper-progenitor-sources`. Raw trajectories: `tmp/progenitor_source_experiment/`.','']
    (OUT/'PROGENITOR_SOURCE_REVIEW.md').write_text('\n'.join(lines))


def plot(effects,nivo):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
    labels=[];net=[];added=[];colors=[]
    for case,(capacity,mode,multiplier) in CASES.items():
        if mode=='off':continue
        g=effects[(effects.case==case)&(effects.arm=='nivo')&(effects.day==90)]
        h=nivo[(nivo.case==case)&(nivo.day==90)]
        labels.append(f'{capacity:g}× capacity, {mode} {multiplier:g}× turnover')
        net.append(g.cancer_cells_change_vs_original_pct.median());added.append(h.cancer_cells_nivo_change_pct.median());colors.append('#2166C1' if mode=='renewal' else '#B45F06')
    for ax,values,title,xlabel in zip(axes,[net,added],['A  Net treated cancer outcome','B  Added nivolumab benefit'],['Cancer vs original nivolumab (%)','Cancer vs matched GVAX (%)']):
        ax.barh(np.arange(len(labels)),values,color=colors);ax.axvline(0,color='#777777',lw=.8);ax.set(title=title,xlabel=xlabel,yticks=np.arange(len(labels)),yticklabels=labels);ax.invert_yaxis()
    fig.suptitle('Day 90: medians of paired effects in 60 frozen patients',fontsize=12)
    fig.savefig(OUT/'progenitor_source.png',dpi=180,bbox_inches='tight');plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid run size')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'progenitor_supply_endpoints.csv';summary=OUT/'progenitor_supply_summary.json'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads(summary.read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference hash mismatch')
    reference=pd.read_csv(refpath).set_index(['sample_index','case','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index');binary=build()
    manifest=dict(protocol='independent-progenitor-sources-v1',population_id=selection['population_id'],sample_indices=ids,cases=CASES,days=DAYS,arms=ARMS,
      build=json.loads((BUILD/'build_manifest.json').read_text()),
      inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(supply.__file__),Path(pex.__file__),Path(followup.__file__),Path(shared.__file__),Path(barrier.__file__),Path(barrier.collagen.__file__),shared.SELECTION,shared.TEMPLATE,shared.DRUGS,theta_path,refpath,summary]},
      scenarios=followup.check_scenarios(),new_branch_min_cadence_hours=.05,solver_max_step_seconds=3600,
      formulas=dict(renewal='multiplier*original_non_drug_exit_rate*P*max(0,1-P/K)',inflow='multiplier*original_non_drug_exit_rate*K*max(0,1-P/K)'),
      policy='No changes to the original diagnosis states or production model. No direct functional-cell debit for the new source. External donor reservoir is unmodeled.')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary,reference) for i in ids]
        for job in as_completed(jobs):records.append(job.result());print(f'{len(records)}/{len(ids)} patients complete',flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']]).sort_values(['sample_index','case','day','arm'])
    frame.to_csv(OUT/'progenitor_source_endpoints.csv',index=False);summarize(frame,manifest)


if __name__=='__main__':main()
