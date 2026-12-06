"""Direct test of nivolumab-induced progenitor-space replenishment feedback.

Same frozen patients, exact days 21/42/60/90. Replay only the GVAX control's
available-space factor in all four functional-to-progenitor fluxes of both
arms. Preserve PD-1 gates, reinvigoration and all remaining dynamic feedback.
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
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_pex_space_runner import build,BUILD
OUT=shared.ROOT/'paper/analysis';DATA=shared.ROOT/'tmp/pex_space_diagnostic'
CASES=('original','rebuilt_original','space_replay');ARMS=('gvax','nivo');DAYS=followup.DAYS
ENV='PDAC_PEX_SPACE_REFERENCE'
MEASURES=('functional_cd8','progenitor_cd8','terminal_cd8','combined_exhausted','exhausted_fraction','exhausted_fraction_cd8','total_cd8','cd8_treg','cancer_cells','natural_space','used_space','pex_inflow','reinvigoration','progenitor_differentiation','antibody_occupancy')


def exhaustion_fluxes(c,p,gate):
    e,pr,x,cancer,v=(c[k] for k in ('V_T.CD8','V_T.CD8_pex','V_T.CD8_exh','C_total','V_T'))
    antigen=p['k_CD8_basal_exh']*e*cancer/(cancer+p['K_C_exh']+p['cell'])*(1-c['H_PD1_C1'])*gate
    treg=p['k_Treg_CD8_exh']*e*c['Tregs_']/(e+c['Tregs_']+p['cell'])*gate*c['H_IL10_Treg']
    pd1=p['k_C_CD8_exh']*e*cancer/(cancer+e+p['cell'])*c['H_PD1_C1']*gate
    stiff=p['k_stiff_CD8_exh']*e*c['H_stiff_Texh']*gate
    inflow=antigen+treg+pd1+stiff
    diff=p['k_pex_diff']*pr;death=p['k_pex_death']*pr;reflux=p['k_pex_reflux']*pr
    reinvig=p['k_reinvig']*pr*c['phi_aPD1_C1']
    terminal_death=p['k_CD8_exh_death']*x
    clearance=p['k_cell_clear']*e*p['K_C2_recruit']/(cancer**2+p['K_C2_recruit'])
    basal=p['k_CD8_T_pro']*e/(1+e/(p['rho_CD8_max']*v+p['cell']))
    vaccine=p['k_CD8_T_vac_pro']*e*c['H_P1_spread']/(1+e/(p['rho_CD8_max']*v+p['cell']))
    eff_death=p['k_CD8_death']*e*(1+e/(p['rho_CD8_crowd']*v+p['cell']))
    entry=barrier.tumor_entry_rate(p['q_CD8_T_in'],v,c['V_C.CD8'],cancer,p['K_C2_recruit'],1-c['H_CXCL12_Texcl'],c['H_vasc'])
    return dict(antigen_inflow=antigen,treg_inflow=treg,pd1_inflow=pd1,stiffness_inflow=stiff,pex_inflow=inflow,
       reinvigoration=reinvig,progenitor_differentiation=diff,progenitor_death=death,progenitor_reflux=reflux,
       terminal_death=terminal_death,effector_clearance=clearance,effector_basal_growth=basal,
       effector_vaccine_growth=vaccine,effector_death=eff_death,effector_entry=entry,
       progenitor_net=inflow-diff-death-reflux-reinvig,
       terminal_net=clearance+diff-terminal_death,
       functional_net=basal+vaccine+entry+reflux+reinvig-eff_death-inflow-clearance)


def derive(raw,names,params,absolute,reference=None):
    values,error=followup.derive(raw,names,params,followup.DEFAULTS)
    c={name:raw[:,i] for i,name in enumerate(names)};p={**followup.DEFAULTS,**params}
    gate=values['pex_available'] if reference is None else np.interp(absolute,reference[:,0],reference[:,1])
    values.update(exhaustion_fluxes(c,p,gate))
    combined=values['progenitor_cd8']+values['terminal_cd8']
    values.update(combined_exhausted=combined,exhausted_fraction=combined/values['total_cd8']*values['cd8_fraction'],
      exhausted_fraction_cd8=combined/values['total_cd8'],natural_space=values['pex_available'],used_space=gate,
      antibody_occupancy=c['phi_aPD1_C1'])
    return values,error


def lineage_budgets(t,v):
    result={}
    terms={'progenitor':('pex_inflow','progenitor_differentiation','progenitor_death','progenitor_reflux','reinvigoration'),
      'terminal':('effector_clearance','progenitor_differentiation','terminal_death'),
      'functional':('effector_basal_growth','effector_vaccine_growth','effector_entry','progenitor_reflux','reinvigoration','effector_death','pex_inflow','effector_clearance')}
    for state,fluxes in terms.items():
        y=v[state+'_cd8'];gross=sum(np.trapezoid(abs(v[k]),t) for k in fluxes)
        result[state+'_balance_relative_residual']=float(abs(y[-1]-y[0]-np.trapezoid(v[state+'_net'],t))/max(abs(y[0]),abs(y[-1]),gross,1.))
    return result


def run_native(binary,xml,snapshot,xml_hash,prefix,arm,day,cadence,reference=None):
    env=dict(os.environ);env.pop(ENV,None)
    if reference is not None:env[ENV]=str(reference)
    cmd=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),'--params-hash',shared.wire_hash(xml_hash),
      '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
      '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
      '--t-end-days',str(day),'--min-cadence-hours',str(cadence),'--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
    process=subprocess.run(cmd,capture_output=True,text=True,timeout=300,env=env)
    prefix.with_suffix('.log').write_text(process.stdout+process.stderr)
    if process.returncode:raise RuntimeError(process.stderr[-1200:])


def run_patient(index,params,manifest_hash,binary,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True);record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old.get('manifest_hash')==manifest_hash and old.get('complete'):
            if any(shared.sha256(Path(r['prefix']).with_suffix('.bin'))!=r['trajectory_sha256'] for r in old['rows']):raise ValueError('cached trajectory changed')
            return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE);xml=folder/'original.xml';xml.write_bytes(renderer.render(params));xml_hash=shared.sha256(xml)
    snapshot=followup.DATA/str(index)/'diagnosis.qsth';sh=shared.QsthHeader.parse(snapshot);snapshot_hash=shared.sha256(snapshot)
    if sh.params_hash!=shared.wire_hash(xml_hash):raise ValueError('snapshot theta binding failed')
    initial=None;rows=[]
    for day in DAYS:
        source=reference.loc[(index,day,'gvax')];prefix=Path(source.prefix)
        if shared.sha256(prefix.with_suffix('.bin'))!=source.trajectory_sha256:raise ValueError('reference hash failed')
        # The rebuilt-original GVAX branch also supplies the dense reference.
        # It is counted once in the design and checked against the pinned run.
        prefix=folder/f'rebuilt_original__gvax_day{day}'
        run_native(binary,xml,snapshot,xml_hash,prefix,'gvax',day,1e-6)
        rt,rh,rn,ns=followup.read_branch(prefix);rv,_=derive(rt,rn,params,(rh.time_days+sh.t_diagnosis_days)*86400)
        if np.diff(rh.time_days).max()*24>1.001:raise ValueError('dense reference spacing exceeds solver max step')
        gate=rv['natural_space']
        if gate.min()<0 or gate.max()>1:raise ValueError('original reference outside unit interval')
        ref=np.column_stack(((rh.time_days+sh.t_diagnosis_days)*86400,gate))
        refpath=folder/f'gvax_day{day}_space.tsv';np.savetxt(refpath,ref,fmt='%.17g')
        for case in CASES:
            for arm in ARMS:
                replay=case=='space_replay';reuse=case=='original'
                if reuse:
                    rowref=reference.loc[(index,day,arm)];prefix=Path(rowref.prefix)
                    if rowref.snapshot_sha256!=snapshot_hash or shared.sha256(prefix.with_suffix('.bin'))!=rowref.trajectory_sha256:raise ValueError('reused branch binding failed')
                else:
                    prefix=folder/f'{case}__{arm}_day{day}'
                dense_reference_branch=case=='rebuilt_original' and arm=='gvax'
                cadence=1e-6 if dense_reference_branch else 1
                for attempt in range(2):
                    if not reuse and not dense_reference_branch:
                        run_native(binary,xml,snapshot,xml_hash,prefix,arm,day,cadence,refpath if replay else None)
                    raw,header,names,ns=followup.read_branch(prefix);t=header.time_days
                    if abs(t[0])>1e-9 or abs(t[-1]-day)>1e-7:raise ValueError('wrong exact horizon')
                    if initial is None:initial=raw[0,:ns].copy()
                    if not np.array_equal(initial,raw[0,:ns]):raise ValueError('starting species changed')
                    v,error=derive(raw,names,params,(t+sh.t_diagnosis_days)*86400,ref if replay else None)
                    if not all(np.isfinite(x).all() for x in v.values()):raise ValueError('nonfinite output')
                    budget=followup.integrate_budget(t,v['cancer_cells'],v);lineage=lineage_budgets(t,v)
                    if max(budget['cancer_balance_relative_residual'],*lineage.values())<followup.BUDGET_TOLERANCE:break
                    if reuse or attempt:raise ValueError(f'population budget failed {lineage}')
                    cadence=.25
                row=dict(sample_index=index,day=day,case=case,arm=arm,reused_reference=reuse,prefix=str(prefix),
                  snapshot_sha256=snapshot_hash,xml_sha256=xml_hash,reference_sha256=shared.sha256(refpath),
                  trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),initial_species_identical=True,
                  native_death_flux_relative_error=error,minimum_natural_space=float(v['natural_space'].min()),
                  minimum_used_space=float(v['used_space'].min()),**budget,**lineage)
                for k in MEASURES:row[k]=float(v[k][-1])
                grid=np.r_[6.,t[(t>6)&(t<day)],float(day)]
                for k in ('antigen_inflow','pd1_inflow','treg_inflow','stiffness_inflow','pex_inflow','reinvigoration','progenitor_differentiation','progenitor_death','progenitor_reflux'):
                    row['integrated_'+k+'_day6_end']=float(np.trapezoid(np.interp(grid,t,v[k]),grid))
                rows.append(row)
    r=dict(manifest_hash=manifest_hash,complete=len(rows)==len(CASES)*len(ARMS)*len(DAYS),rows=rows)
    record_path.write_text(json.dumps(r,indent=2)+'\n');return r


def paired_effects(frame):
    if frame.duplicated(['sample_index','case','day','arm']).any():raise ValueError('duplicate branch')
    controls=[];effects=[]
    for (index,day),g in frame.groupby(['sample_index','day']):
        p=g.set_index(['case','arm'])
        if set(p.index)!={(c,a) for c in CASES for a in ARMS}:raise ValueError('incomplete paired design')
        for case in CASES:
            a,b=p.loc[(case,'gvax')],p.loc[(case,'nivo')]
            row=dict(sample_index=index,day=day,case=case)
            for k in MEASURES:row[k+'_nivo_change_pct']=barrier.relative_change(b[k],a[k])
            for k in ('pex_inflow','reinvigoration','progenitor_differentiation'):
                column='integrated_'+k+'_day6_end';row[column+'_nivo_change_pct']=barrier.relative_change(b[column],a[column])
                row[column+'_nivo_difference']=b[column]-a[column]
            for k in ('functional_cd8','combined_exhausted','cancer_cells'):
                original=p.loc[('original','nivo')];row[k+'_nivo_replay_vs_original_pct']=barrier.relative_change(b[k],original[k])
            effects.append(row)
            for arm in ARMS:
                if case=='rebuilt_original' or (case=='space_replay' and arm=='gvax'):
                    original=p.loc[('original',arm)]
                    current=p.loc[(case,arm)]
                    gates=('natural_space','used_space','antibody_occupancy')
                    fluxes=('pex_inflow','reinvigoration','progenitor_differentiation')
                    population=[k for k in MEASURES if k not in (*gates,*fluxes)]
                    controls.append(dict(sample_index=index,day=day,case=case,arm=arm,
                      maximum_population_relative_error=max(abs(current[k]/original[k]-1) for k in population),
                      maximum_gate_absolute_error=max(abs(current[k]-original[k]) for k in gates),
                      maximum_flux_scaled_error=max(abs(current[k]-original[k])/max(abs(original[k]),1.) for k in fluxes)))
    return pd.DataFrame(effects),pd.DataFrame(controls)


def summarize(frame,manifest):
    effects,controls=paired_effects(frame)
    effects.to_csv(OUT/'pex_space_effects.csv',index=False);controls.to_csv(OUT/'pex_space_controls.csv',index=False)
    # Instantaneous entry rates amplify small errors when the available-space
    # factor nearly cancels to zero. Require tighter population/gate controls
    # and independently verify integrated lineage conservation.
    if controls.maximum_population_relative_error.max()>1e-3 or controls.maximum_gate_absolute_error.max()>1e-3 or controls.maximum_flux_scaled_error.max()>.01:raise ValueError('numerical controls failed')
    summaries=[]
    for (day,case),g in effects.groupby(['day','case']):
        summaries.append(dict(day=int(day),case=case,n=len(g),**{k:barrier.quantiles(g[k]) for k in g if k.endswith(('_pct','_difference'))}))
    report=dict(n_patients=int(frame.sample_index.nunique()),n_successful_branches=len(frame),n_new_branches=int((~frame.reused_reference).sum()),
      n_reused_branches=int(frame.reused_reference.sum()),scope='Frozen patients from one posterior population; ranges describe patients, not posterior uncertainty',
      manifest=manifest,summaries=summaries,control_tolerances=dict(population_relative=.001,gate_absolute=.001,instantaneous_flux_scaled=.01),validation=dict(identical_starting_species=bool(frame.initial_species_identical.all()),
       **{k:float(controls[k].max()) for k in ('maximum_population_relative_error','maximum_gate_absolute_error','maximum_flux_scaled_error')},
       minimum_natural_space=float(frame.minimum_natural_space.min()),minimum_used_space=float(frame.minimum_used_space.min()),
       **{'maximum_'+k:float(frame[k].max()) for k in frame if k.endswith(('relative_residual','relative_error'))}),
      endpoints_sha256=shared.sha256(OUT/'pex_space_endpoints.csv'))
    (OUT/'pex_space_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    write_review(report,effects);print(json.dumps({'branches':len(frame),'validation':report['validation']},indent=2))


def write_review(report,effects):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10.5,4),constrained_layout=True)
    for ax,key,title in zip(axes,['combined_exhausted_nivo_change_pct','functional_cd8_nivo_change_pct'],['A  Combined exhausted-cell count','B  Functional CD8 count']):
        for case,label,color in [('original','Original model','#777777'),('space_replay','GVAX-only progenitor-space replay','#2166C1')]:
            g=effects[effects.case==case].groupby('day')[key].median();ax.plot(g.index,g.values,marker='o',label=label,color=color)
        ax.axhline(0,color='#aaaaaa',lw=.8);ax.set(title=title,xlabel='Days after diagnosis',ylabel='Added nivolumab effect (%)')
    h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='outside lower center',ncol=2,fontsize=9)
    fig.savefig(OUT/'pex_space_diagnostic.png',dpi=180,bbox_inches='tight');plt.close(fig)
    lines=['# Nivolumab progenitor-space replenishment diagnostic','',
      'Replay each patient’s original GVAX-only available-progenitor-space factor in all four entry routes (antigen, Treg, PD-1 and stiffness) of both drug arms. PD-1 effects, reinvigoration, volume and all other feedback remain dynamic.',
      '',f"{report['n_patients']} patients, {report['n_successful_branches']} branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused). Exact horizons: 21/42/60/90 days.",
      '', 'The reference is the dimensionless factor 1 - P/(rho_pex_max × volume + 1). We hold this factor fixed to its GVAX trajectory, not the number or density of progenitor cells. Production code and binary are unchanged. The isolated runner uses finite-difference Jacobians.',
      '', '| Day | Setting | Exhausted count % | Exhausted/all cells % | Progenitor count % | Functional CD8 % | Cancer % |',
      '| --- | --- | ---: | ---: | ---: | ---: | ---: |']
    for r in report['summaries']:
        if r['case']=='rebuilt_original':continue
        keys=['combined_exhausted_nivo_change_pct','exhausted_fraction_nivo_change_pct','progenitor_cd8_nivo_change_pct','functional_cd8_nivo_change_pct','cancer_cells_nivo_change_pct']
        lines.append(f"| {r['day']} | {r['case']} | "+' | '.join(f"{r[k]['median']:+.3f}" for k in keys)+' |')
    lines+=['','## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
      'Control tolerances are 0.1% relative for populations, 0.001 absolute for bounded gates, and 1% for instantaneous flux errors scaled by max(original flux, 1 cell/day). Near-cancellation in the available-space factor amplifies instantaneous entry-rate differences, so integrated lineage balances are independently required. Control errors use relative population errors, absolute errors for bounded gates, and flux errors scaled by max(original flux, 1 cell/day) to avoid dividing by vanishing GVAX-only reinvigoration. Controls include rebuilt-original branches in both arms and self-replay in the GVAX arm supplying the reference. Original full diagnosis species are identical, original snapshot binding is checked, and parameter XMLs are unchanged. The isolated runner caps solver steps at one hour. The rebuilt-original GVAX branch supplies reference output at essentially every solver step, with a verified maximum gap of one hour, with linear interpolation in absolute solver seconds.',
      '', 'Functional, progenitor and terminal CD8 population balances and cancer growth/death budgets are verified. Fluxes use the actual replay factor rather than the state-based factor for modified branches. Integrated exhaustion entry and reinvigoration from day 6 to each endpoint are stored separately. These do not identify clinical PD-1/EOMES marker-defined cells.',
      '', 'Reproduce: `make paper-pex-space`. Raw trajectories and build: `tmp/pex_space_diagnostic/`, `tmp/pex_space_runner/`.', '']
    (OUT/'PEX_SPACE_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid run size')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'treatment_followup_endpoints.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads((OUT/'treatment_followup_summary.json').read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference hash failed')
    reference=pd.read_csv(refpath).set_index(['sample_index','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index');binary=build()
    manifest=dict(protocol='nivolumab-progenitor-space-replay-v1',sample_indices=ids,cases=CASES,arms=ARMS,horizons_days=DAYS,
      build=json.loads((BUILD/'build_manifest.json').read_text()),
      inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(followup.__file__),Path(barrier.__file__),Path(barrier.collagen.__file__),Path(shared.__file__),shared.SELECTION,theta_path,shared.TEMPLATE,shared.DRUGS,refpath]},
      scenarios=followup.check_scenarios(),new_branch_cadence_hours=1,reference_cadence_hours=1e-6,solver_max_step_seconds=3600,reference='Every-step rebuilt-original GVAX progenitor-space factor, same reference for both arms, linear interpolation in absolute solver seconds')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary,reference) for i in ids]
        for job in as_completed(jobs):records.append(job.result());print(f'{len(records)}/{len(ids)} patients complete',flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']]).sort_values(['sample_index','case','day','arm'])
    frame.to_csv(OUT/'pex_space_endpoints.csv',index=False);summarize(frame,manifest)


if __name__=='__main__':main()
