"""Compare collagen, CXCL12 production, and combined stromal perturbations.

Question 3: same frozen diagnosis states, Cy or Cy+GVAX, exact days 21/42/60/90.
Original and collagen-half controls reuse the validated question-2 trajectories.
CXCL12 source rates in both iCAFs and cancer cells are reduced together.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[4];sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'tmp/cache'))
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import collagen_vaccine_interaction as collagen
from paper.analysis.native import run_pex_counterfactuals as shared

OUT=shared.ROOT/'paper/analysis'
DATA=ROOT/'tmp/stromal_barrier_comparison'
ARMS=collagen.ARMS;DAYS=followup.DAYS
CX_PARAMETERS=('k_CXCL12_sec_iCAF','k_CXCL12_sec_cancer')
CASES={'original':(1.,1.),'collagen_half':(.5,1.),'cxcl12_half':(1.,.5),
       'combined_half':(.5,.5),'cxcl12_tenth':(1.,.1),'combined_tenth':(.5,.1)}
REUSED={'original':'original','collagen_half':'production_50pct'}
MEASURES=collagen.MEASURES+('cxcl12_concentration','cxcl12_amount','cxcl12_production',
                         'cd8_entry_access','cd8_entry_rate','helper_entry_rate')


def intervention(params,case):
    if case not in CASES:raise ValueError('unknown intervention')
    col,cx=CASES[case];changed=dict(params)
    for key,factor in [(collagen.PARAMETER,col),*((k,cx) for k in CX_PARAMETERS)]:
        if not np.isfinite(params[key]) or params[key]<=0:raise ValueError('positive original production required')
        changed[key]*=factor
    expected=({collagen.PARAMETER} if col!=1 else set()) | (set(CX_PARAMETERS) if cx!=1 else set())
    if {k for k in params if params[k]!=changed[k]}!=expected:raise ValueError('unexpected parameter change')
    return changed


def cxcl12_fluxes(concentration,volume,icaf,cancer,params):
    """Native concentration nM, volume mL, source nmol/cell/day -> pmol/day."""
    amount=concentration*volume
    production=1000*(params[CX_PARAMETERS[0]]*icaf+params[CX_PARAMETERS[1]]*cancer)
    degradation=params['k_CXCL12_deg']*amount
    return amount,production,degradation


def tumor_entry_rate(q_per_ml_min,volume,central_cells,cancer,cancer_squared_scale,access,vascular_gate):
    return 1440*q_per_ml_min*volume*central_cells*(cancer*cancer/(cancer*cancer+cancer_squared_scale))*access*vascular_gate


def derive(trajectory,names,params):
    with np.errstate(divide='ignore',invalid='ignore'):
        values,native_error=collagen.derive(trajectory,names,params)
    c={name:trajectory[:,i] for i,name in enumerate(names)}
    p=lambda key:float(params.get(key,followup.DEFAULTS.get(key)))
    volume=values['tumor_volume_ml'];cancer=values['cancer_cells']
    cp={key:p(key) for key in (*CX_PARAMETERS,'k_CXCL12_deg')}
    amount,production,degradation=cxcl12_fluxes(c['V_T.CXCL12'],volume,c['V_T.iCAF'],cancer,cp)
    access=values['cd8_entry_access']
    # Native entry coefficients are per mL/min; output fluxes are cells/day.
    cd8_entry=tumor_entry_rate(p('q_CD8_T_in'),volume,c['V_C.CD8'],cancer,p('K_C2_recruit'),access,c['H_vasc'])
    helper_entry=tumor_entry_rate(p('q_Treg_T_in'),volume,c['V_C.Th'],cancer,p('K_C2_recruit'),access,c['H_vasc'])
    values.update(cxcl12_concentration=c['V_T.CXCL12'],cxcl12_amount=amount,
                  cxcl12_production=production,cxcl12_degradation=degradation,
                  cd8_entry_rate=cd8_entry,helper_entry_rate=helper_entry,
                  growth_rate_per_cancer=p('k_C1_growth')*np.log(np.maximum(values['cancer_capacity']/(cancer+p('cell')),1.)),
                  killing_per_functional_cd8=np.divide(values['cd8_killing'],values['functional_cd8'],out=np.zeros_like(cancer),where=values['functional_cd8']>0))
    return values,native_error


def balance_error(time,values,state,production,degradation):
    amount=values[state]
    produced=np.trapezoid(values[production],time);removed=np.trapezoid(values[degradation],time)
    net=produced-removed
    return float(abs(amount[-1]-amount[0]-net)/max(abs(amount[0]),abs(amount[-1]),abs(produced)+abs(removed),1e-12))


def run_patient(index,params,manifest_hash,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True)
    record_path=folder/'record.json'
    if record_path.exists():
        r=json.loads(record_path.read_text())
        if r.get('manifest_hash')==manifest_hash and r.get('complete'):
            for row in r['rows']:
                if shared.sha256(Path(row['prefix']).with_suffix('.bin'))!=row['trajectory_sha256']:raise ValueError('cached trajectory changed')
            return r
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=folder/'diagnosis.qsth';source=followup.DATA/str(index)/'diagnosis.qsth'
    if shared.QsthHeader.parse(source).params_hash!=shared.wire_hash(original_hash):raise ValueError('original diagnosis mismatch')
    shutil.copyfile(source,snapshot);snapshot_hash=shared.sha256(snapshot)
    rows=[];failures=[];initial=None
    for case,(colfactor,cxfactor) in CASES.items():
        changed=intervention(params,case);xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(changed))
        xml_hash=shared.sha256(xml)
        for day in DAYS:
            for arm in ARMS:
                reuse=case in REUSED
                ref=reference.loc[(index,REUSED[case],day,arm)] if reuse else None
                prefix=Path(ref.prefix) if reuse else folder/f'{case}__{arm}_day{day}'
                try:
                    cadence=int(ref.cadence_hours) if reuse else 6
                    if reuse:
                        if xml_hash!=ref.branch_xml_sha256 or shared.sha256(prefix.with_suffix('.bin'))!=ref.trajectory_sha256:raise ValueError('reused parameters or trajectory mismatch')
                        trajectory,header,names,n_species=followup.read_branch(prefix)
                    else:
                        trajectory,header,names,n_species=collagen.changed_branch(changed,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence)
                    time=header.time_days
                    if abs(time[0])>1e-9 or abs(time[-1]-day)>1e-7:raise ValueError('wrong horizon')
                    if initial is None:initial=trajectory[0,:n_species].copy()
                    if not np.array_equal(initial,trajectory[0,:n_species]):raise ValueError('starting species changed')
                    values,native_error=derive(trajectory,names,changed)
                    budget=followup.integrate_budget(time,values['cancer_cells'],values)
                    colerror=balance_error(time,values,'collagen_mass','collagen_production','collagen_degradation')
                    cxerror=balance_error(time,values,'cxcl12_amount','cxcl12_production','cxcl12_degradation')
                    if not reuse and max(budget['cancer_balance_relative_residual'],colerror,cxerror)>followup.BUDGET_TOLERANCE:
                        cadence=1
                        trajectory,header,names,n_species=collagen.changed_branch(changed,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence)
                        time=header.time_days
                        if not np.array_equal(initial,trajectory[0,:n_species]):raise ValueError('baseline changed on refinement')
                        values,native_error=derive(trajectory,names,changed)
                        budget=followup.integrate_budget(time,values['cancer_cells'],values)
                        colerror=balance_error(time,values,'collagen_mass','collagen_production','collagen_degradation')
                        cxerror=balance_error(time,values,'cxcl12_amount','cxcl12_production','cxcl12_degradation')
                    if max(budget['cancer_balance_relative_residual'],colerror,cxerror)>followup.BUDGET_TOLERANCE:
                        raise ValueError(f'mass-balance error: cancer {budget}, collagen {colerror}, CXCL12 {cxerror}')
                    if not all(np.isfinite(v).all() for v in values.values()):raise ValueError('nonfinite derived output')
                    row={'sample_index':index,'case':case,'arm':arm,'day':day,'collagen_factor':colfactor,'cxcl12_factor':cxfactor,
                         'initial_species_identical':True,'reused_reference':reuse,'original_xml_sha256':original_hash,
                         'branch_xml_sha256':xml_hash,'snapshot_sha256':snapshot_hash,
                         'trajectory_sha256':shared.sha256(prefix.with_suffix('.bin')),'prefix':str(prefix),'cadence_hours':cadence,
                         'native_death_flux_relative_error':native_error,'collagen_balance_relative_residual':colerror,
                         'cxcl12_balance_relative_residual':cxerror,**budget}
                    row.update({key:changed[key] for key in (collagen.PARAMETER,*CX_PARAMETERS)})
                    for key,value in values.items():row[key]=float(value[-1]);row[f'{key}__baseline']=float(value[0])
                    rows.append(row)
                except Exception as exc:failures.append({'sample_index':index,'case':case,'day':day,'arm':arm,'error':str(exc)})
    r={'sample_index':index,'manifest_hash':manifest_hash,'complete':len(rows)==len(CASES)*len(DAYS)*len(ARMS),'rows':rows,'failures':failures}
    record_path.write_text(json.dumps(r,indent=2)+'\n');return r


def relative_change(a,b):
    return float(100*(a/b-1)) if b>0 else np.nan


def quantiles(values):
    x=np.asarray(values,float);x=x[np.isfinite(x)]
    return {'n_valid':len(x),**followup.quantiles(x)} if len(x) else {'n_valid':0,'q10':None,'median':None,'q90':None}


def compare(frame):
    if frame.duplicated(['sample_index','case','arm','day']).any():raise ValueError('duplicate branches')
    effects=[];vaccine=[];combinations=[]
    for (index,day),g in frame.groupby(['sample_index','day']):
        p=g.set_index(['case','arm'])
        if set(p.index)!=set((case,arm) for case in CASES for arm in ARMS):continue
        baseline=p.iloc[0].cancer_cells__baseline
        if not p.cancer_cells__baseline.eq(baseline).all():raise ValueError('baseline cancer changed')
        for case in CASES:
            for arm in ARMS:
                a,b=p.loc[(case,arm)],p.loc[('original',arm)]
                row={'sample_index':index,'case':case,'arm':arm,'day':day,'baseline_cancer_cells':baseline}
                for key in MEASURES:row[f'{key}_change_pct']=relative_change(a[key],b[key])
                effects.append(row)
            a,b=p.loc[(case,'gvax')],p.loc[(case,'cy_only')]
            a0,b0=p.loc[('original','gvax')],p.loc[('original','cy_only')]
            vaccine.append({'sample_index':index,'case':case,'day':day,
                            'vaccine_cancer_effect_pct':relative_change(a.cancer_cells,b.cancer_cells),
                            'vaccine_cancer_effect_change_pp':relative_change(a.cancer_cells,b.cancer_cells)-relative_change(a0.cancer_cells,b0.cancer_cells),
                            'vaccine_cancer_interaction_pct_baseline':100*((a.cancer_cells-b.cancer_cells)-(a0.cancer_cells-b0.cancer_cells))/baseline})
        for cx,combined in [('cxcl12_half','combined_half'),('cxcl12_tenth','combined_tenth')]:
            for arm in ARMS:
                both,col,chem,original=(p.loc[(case,arm)] for case in (combined,'collagen_half',cx,'original'))
                combinations.append({'sample_index':index,'day':day,'arm':arm,'case':combined,
                                     'cancer_change_vs_collagen_pct':relative_change(both.cancer_cells,col.cancer_cells),
                                     'cancer_change_vs_cxcl12_pct':relative_change(both.cancer_cells,chem.cancer_cells),
                                     'combined_better_than_both_single':both.cancer_cells<min(col.cancer_cells,chem.cancer_cells),
                                     'stromal_additive_cancer_interaction_pct_baseline':100*(both.cancer_cells-col.cancer_cells-chem.cancer_cells+original.cancer_cells)/baseline})
    return pd.DataFrame(effects),pd.DataFrame(vaccine),pd.DataFrame(combinations)


def validate(frame,reference):
    if not frame.initial_species_identical.all() or not frame.groupby('sample_index').snapshot_sha256.nunique().eq(1).all():raise ValueError('diagnosis state mismatch')
    original_errors=[];initial_errors=[]
    for _,row in frame[frame.reused_reference].iterrows():
        ref=reference.loc[(row.sample_index,REUSED[row.case],row.day,row.arm)]
        for key in ('cancer_cells','tumor_volume_ml','functional_cd8','collagen_mass','cd8_entry_access'):
            original_errors.append(abs(row[key]-ref[key])/max(abs(ref[key]),1e-12))
    for (_,_,_),g in frame.groupby(['sample_index','day','arm']):
        original=g[g.case=='original'].iloc[0]
        for _,row in g.iterrows():
            for key,factor in [(collagen.PARAMETER,row.collagen_factor),*((k,row.cxcl12_factor) for k in CX_PARAMETERS)]:
                if not np.isclose(row[key],original[key]*factor,rtol=1e-12):raise ValueError('wrong intervention factor')
            for key,factor in [('collagen_production',row.collagen_factor),('cxcl12_production',row.cxcl12_factor)]:
                expected=original[f'{key}__baseline']*factor
                initial_errors.append(abs(row[f'{key}__baseline']-expected)/max(abs(expected),1e-12))
            for key in ('cancer_cells','collagen_mass','cxcl12_amount','tumor_volume_ml','functional_cd8'):
                if row[f'{key}__baseline']!=original[f'{key}__baseline']:raise ValueError('initial quantities changed')
    if max(original_errors)>1e-9 or max(initial_errors)>1e-9:raise ValueError('reference or scaling control failed')
    return {'identical_starting_species':True,'reused_endpoint_checks':len(original_errors),
            'maximum_reused_endpoint_relative_error':max(original_errors),'maximum_initial_source_scaling_error':max(initial_errors),
            **{f'maximum_{key}':float(frame[key].max()) for key in ('native_death_flux_relative_error','cancer_balance_relative_residual','collagen_balance_relative_residual','cxcl12_balance_relative_residual')}}


def summarize(frame,records,manifest,reference,n):
    effects,vaccine,combinations=compare(frame)
    for name,data in [('effects',effects),('vaccine_effects',vaccine),('combinations',combinations)]:data.to_csv(OUT/f'stromal_barrier_{name}.csv',index=False)
    summaries={};vsummaries={};csummaries={}
    for (case,arm,day),g in effects.groupby(['case','arm','day']):
        summaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={'n_patients':len(g),**{key:quantiles(g[key]) for key in g if key.endswith('_pct')},
            'fraction_cancer_increased':float((g.cancer_cells_change_pct>0).mean())}
    for (case,day),g in vaccine.groupby(['case','day']):
        vsummaries.setdefault(case,{})[str(day)]={key:quantiles(g[key]) for key in ('vaccine_cancer_effect_pct','vaccine_cancer_effect_change_pp','vaccine_cancer_interaction_pct_baseline')}
    for (case,arm,day),g in combinations.groupby(['case','arm','day']):
        csummaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={key:quantiles(g[key]) for key in ('cancer_change_vs_collagen_pct','cancer_change_vs_cxcl12_pct','stromal_additive_cancer_interaction_pct_baseline')}
        csummaries[case][arm][str(day)]['fraction_combined_better_than_both_single']=float(g.combined_better_than_both_single.mean())
    report={'manifest':manifest,'n_requested':n,'n_complete_patients':sum(r['complete'] for r in records),
            'n_successful_branches':len(frame),'n_new_branches':int((~frame.reused_reference).sum()),
            'n_reused_branches':int(frame.reused_reference.sum()),'failures':[x for r in records for x in r['failures']],
            'validation':validate(frame,reference),'effects':summaries,'vaccine_effects':vsummaries,'combinations':csummaries,
            'scope':'one frozen posterior population; patient ranges are not posterior uncertainty',
            'endpoints_sha256':shared.sha256(OUT/'stromal_barrier_endpoints.csv')}
    (OUT/'stromal_barrier_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    plot(effects,n)
    lines=['# Physical matrix versus CXCL12 production','',
           'Question 3: do collagen reduction and CXCL12 reduction affect different steps of the vaccine response?',
           '',f"Patients: {n}; complete: {report['n_complete_patients']}; branches: {len(frame)} ({report['n_new_branches']} new, {report['n_reused_branches']} reused).",
           'Collagen production is original or 50%. Both modeled CXCL12 source rates (iCAF and cancer) are original, 50%, or 10%.',
           'All branches share original diagnosis states. Arms: Cy alone and Cy+GVAX. Exact days: 21, 42, 60, 90. No redosing or surgery.',
           'These are mechanistic production reductions, not equivalent drug doses. The CXCL12 gate affects modeled CD8 and conventional helper-cell tumor entry.',
           '', '| Case | Arm | Day | Collagen mass (%) | CXCL12 concentration (%) | CD8 entry rate (%) | CD8 cancer access (%) | Functional CD8 (%) | CD8 killing per cancer cell (%) | Viable cancer (%) | Total volume (%) |',
           '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |']
    keys=('collagen_mass','cxcl12_concentration','cd8_entry_rate','cd8_cancer_access','functional_cd8','cd8_kill_rate_per_cancer','cancer_cells','tumor_volume_ml')
    for case in CASES:
        if case=='original':continue
        for arm in ARMS:
            for day,g in summaries[case][arm].items():
                vals=[g[f'{key}_change_pct']['median'] for key in keys]
                lines.append(f'| {case} | {arm} | {day} | '+' | '.join('undefined' if v is None else f'{v:+.3f}' for v in vals)+' |')
    lines+=['','## Combined interventions','',
            'Net intervention effects compare each case with unchanged production under the same vaccine setting. Vaccine effects compare Cy+GVAX with Cy alone within a production setting.',
            'The additive stromal interaction is (combined cancer count − collagen-only count − CXCL12-only count + original count), divided by diagnosis cancer count. Its sign depends on this additive outcome scale.',
            '', '| Combination | Arm | Day | Cancer change vs collagen only (%) | Cancer change vs CXCL12 only (%) | Patients with fewer cancer cells than both single interventions (%) |',
            '| --- | --- | --- | --- | --- | --- |']
    for case,arms in csummaries.items():
        for arm,days in arms.items():
            for day,g in days.items():
                lines.append(f"| {case} | {arm} | {day} | {g['cancer_change_vs_collagen_pct']['median']:+.3f} | {g['cancer_change_vs_cxcl12_pct']['median']:+.3f} | {100*g['fraction_combined_better_than_both_single']:.1f} |")
    lines+=['','## Validation','','```json',json.dumps(report['validation'],indent=2),'```','',
            'Native exported CXCL12 is a concentration in nM. Multiplication by tumor volume in mL gives pmol; source rates in nmol/cell/day are multiplied by 1000 for the pmol/day budget.',
            'Native CD8 and helper entry coefficients are per mL/min; reconstructed cells/day fluxes include a factor of 1440.',
            'Snapshots remain bound to original parameters and are never retagged. Changed XMLs and all reference trajectories have separate recorded hashes.',
            'All reported effects are paired patient effects in one previously selected posterior population. Route-specific contributions are not isolated by the production factorial alone.',
            '', 'Reproduce: make paper-stromal-barriers','']
    (OUT/'STROMAL_BARRIER_REVIEW.md').write_text('\n'.join(lines))
    print(json.dumps({'branches':len(frame),'validation':report['validation']},indent=2),flush=True)


def plot(effects,n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,2,figsize=(11,7.5),constrained_layout=True)
    colors={'collagen_half':'#777777','cxcl12_half':'#B45F06','combined_half':'#2166C1','cxcl12_tenth':'#9B5555','combined_tenth':'#558D55'}
    labels={'collagen_half':'Collagen production 50%','cxcl12_half':'CXCL12 production 50%','combined_half':'Both 50%',
            'cxcl12_tenth':'CXCL12 production 10%','combined_tenth':'Collagen 50%, CXCL12 10%'}
    for case,color in colors.items():
        g=effects[(effects.case==case)&(effects.arm=='gvax')].groupby('day').median(numeric_only=True)
        for ax,key in zip(axes.flat,['cd8_entry_rate','cd8_cancer_access','functional_cd8','cancer_cells']):
            y=g[f'{key}_change_pct']
            ax.plot(g.index,y,color=color,marker='o',label=labels[case])
    for ax,title in zip(axes.flat,['A  CD8 entry into tumor','B  CD8 access to cancer cells','C  Functional CD8 count','D  Viable cancer-cell burden']):
        ax.axhline(0,color='#aaaaaa',lw=.8);ax.set(title=title,xlabel='Days after diagnosis',ylabel='Paired change vs unchanged production (%)')
    axes[0,0].legend(fontsize=8)
    fig.suptitle(f'Stromal interventions with Cy + GVAX: {n} frozen patients\nLines show medians of paired patient effects',fontsize=12)
    fig.savefig(OUT/'stromal_barrier_comparison.png',dpi=180);plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args();selection=json.loads(shared.SELECTION.read_text())
    if not 1<=args.n<=len(selection['sample_indices']) or args.workers<1:raise ValueError('invalid cohort or workers')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released binary or pool changed')
    refpath=OUT/'collagen_vaccine_endpoints.csv';refsummary=OUT/'collagen_vaccine_summary.json'
    if json.loads(refsummary.read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('question-2 reference hash mismatch')
    ids=selection['sample_indices'][:args.n]
    reference=pd.read_csv(refpath);reference=reference[reference.sample_index.isin(ids)&reference.case.isin(REUSED.values())].set_index(['sample_index','case','day','arm'])
    if len(reference)!=len(ids)*len(REUSED)*len(DAYS)*len(ARMS):raise ValueError('incomplete reference design')
    theta=pd.read_csv(theta_path).set_index('sample_index').loc[ids]
    manifest={'protocol':'collagen-cxcl12-vaccine-factorial-v1','population_id':selection['population_id'],
              'script_sha256':shared.sha256(Path(__file__)),'collagen_script_sha256':shared.sha256(Path(collagen.__file__)),
              'followup_script_sha256':shared.sha256(Path(followup.__file__)),'binary_sha256':shared.sha256(shared.BINARY),
              'selection_sha256':shared.sha256(shared.SELECTION),'theta_sha256':shared.sha256(theta_path),
              'template_sha256':shared.sha256(shared.TEMPLATE),'drugs_sha256':shared.sha256(shared.DRUGS),
              'reference_endpoints_sha256':shared.sha256(refpath),'reference_summary_sha256':shared.sha256(refsummary),
              'model_rhs_sha256':shared.sha256(shared.MODEL/'cpp/qsp/ode/ODE_system.cpp'),
              'scenarios':followup.check_scenarios(),'cases':CASES,'cxcl12_parameters':CX_PARAMETERS,
              'horizons_days':DAYS,'arms':ARMS,'sample_indices':ids,'snapshot_policy':'original-theta binding checked; identical starting states; no retagging',
              'unit_conventions':{'cxcl12_concentration':'nM','volume':'mL','cxcl12_amount':'pmol','source_to_pmol':1000,'entry_rate_minutes_to_days':1440}}
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True,exist_ok=True);(DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,reference):i for i in ids}
        for job in as_completed(jobs):
            r=job.result();records.append(r);print(f"{len(records)}/{len(ids)} patient {r['sample_index']}: {len(r['rows'])}/48 branches, {len(r['failures'])} failures",flush=True)
    frame=pd.DataFrame([row for r in records for row in r['rows']])
    if frame.empty:
        (DATA/'failures.json').write_text(json.dumps(records,indent=2)+'\n');raise SystemExit('no successful branches; see failure records')
    frame=frame.sort_values(['sample_index','case','day','arm']);frame.to_csv(OUT/'stromal_barrier_endpoints.csv',index=False)
    summarize(frame,records,manifest,reference,len(ids))
    if any(not r['complete'] for r in records):raise SystemExit('incomplete experiment: see failures')


if __name__=='__main__':main()
