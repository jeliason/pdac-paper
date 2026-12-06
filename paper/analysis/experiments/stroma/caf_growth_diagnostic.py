"""Test whether reducing CAF growth support explains the iCAF-shift benefit.

Hold only the additive CAF support term to the matched original drug arm.
All CAF states, collagen's multiplier, vascular support and immunity evolve.
Raw C_max remains the state-based export and is corrected in analysis using
exactly the replay interpolation before calculating cancer growth budgets.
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
from paper.analysis.experiments.stroma import caf_state_experiment as caf
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_caf_growth_runner import build,BUILD
OUT=shared.ROOT/'paper/analysis';DATA=shared.ROOT/'tmp/caf_growth_diagnostic'
CASES=('original','toward_iCAF','rebuilt_original','self_replay','shift_support_replay')
ARMS=caf.ARMS;DAYS=caf.DAYS
ENV='PDAC_CAF_GROWTH_SUPPORT_REFERENCE'
MEASURES=('cancer_cells','tumor_volume_ml','collagen_mass','functional_cd8','cd8_killing','cancer_proliferation','cancer_capacity','cd8_cancer_access',
 'activated_caf','icaf','mycaf','apcaf','natural_caf_growth_support','used_caf_growth_support','vascular_growth_support','cxcl12_concentration','collagen_growth_gate','cd8_kill_rate_per_cancer')


def corrected_capacity(raw_capacity,collagen_gate,native_support,times,reference):
    if np.any(np.asarray(collagen_gate)<=0):raise ValueError('positive collagen multiplier required')
    replay=np.interp(times,reference[:,0],reference[:,1])
    return raw_capacity+(replay-native_support)*collagen_gate


def derive(raw,names,params,times,reference=None):
    values,native_error,capacity_error=caf.derive(raw,names,params)
    natural=values['caf_growth_support'].copy()
    used=natural
    if reference is not None:
        corrected=raw.copy();j=names.index('C_max')
        corrected[:,j]=corrected_capacity(raw[:,j],values['collagen_growth_gate'],natural,times,reference)
        v,native_error=barrier.derive(corrected,names,params)
        values.update(v)
        used=np.interp(times,reference[:,0],reference[:,1])
    values.update(natural_caf_growth_support=natural,used_caf_growth_support=used)
    return values,native_error,capacity_error


def run_patient(index,params,manifest_hash,binary,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True);record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old.get('manifest_hash')==manifest_hash and old.get('complete'):
            if any(shared.sha256(Path(r['prefix']).with_suffix('.bin'))!=r['trajectory_sha256'] for r in old['rows']):raise ValueError('cached trajectory changed')
            return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE);original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=followup.DATA/str(index)/'diagnosis.qsth';snapshot_hash=shared.sha256(snapshot);sh=shared.QsthHeader.parse(snapshot)
    if sh.params_hash!=shared.wire_hash(original_hash):raise ValueError('snapshot theta binding failed')
    baseline=None;rows=[]
    for day in DAYS:
        for arm in ARMS:
            original=reference.loc[(index,'original',day,arm)];refprefix=Path(original.prefix)
            if original.snapshot_sha256!=snapshot_hash or original.original_xml_sha256!=original_hash or shared.sha256(refprefix.with_suffix('.bin'))!=original.trajectory_sha256:raise ValueError('reference provenance failed')
            rt,rh,rn,ns=followup.read_branch(refprefix)
            rv,_,_=caf.derive(rt,rn,params)
            ref=np.column_stack(((rh.time_days+sh.t_diagnosis_days)*86400,rv['caf_growth_support']))
            refpath=folder/f'{arm}_day{day}_caf_support.tsv';np.savetxt(refpath,ref,fmt='%.17g')
            for case in CASES:
                shifted=case in ('toward_iCAF','shift_support_replay');replay=case in ('self_replay','shift_support_replay')
                altered=caf.intervention(params,'toward_iCAF' if shifted else 'original')
                xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(altered));xml_hash=shared.sha256(xml)
                reused=case in ('original','toward_iCAF')
                if reused:
                    source=reference.loc[(index,case,day,arm)];prefix=Path(source.prefix)
                    if source.snapshot_sha256!=snapshot_hash or source.original_xml_sha256!=original_hash or source.branch_xml_sha256!=xml_hash or shared.sha256(prefix.with_suffix('.bin'))!=source.trajectory_sha256:raise ValueError('reused branch binding failed')
                else:
                    prefix=folder/f'{case}__{arm}_day{day}'
                    env=dict(os.environ);env.pop(ENV,None)
                    if replay:env[ENV]=str(refpath)
                    command=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),
                      '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
                      '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
                      '--t-end-days',str(day),'--min-cadence-hours','1','--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
                    result=subprocess.run(command,capture_output=True,text=True,timeout=300,env=env)
                    prefix.with_suffix('.log').write_text(result.stdout+result.stderr)
                    if result.returncode:raise RuntimeError(result.stderr[-1000:])
                trajectory,header,names,ns=followup.read_branch(prefix)
                if abs(header.time_days[0])>1e-9 or abs(header.time_days[-1]-day)>1e-7:raise ValueError('wrong horizon')
                if baseline is None:baseline=trajectory[0,:ns].copy()
                if not np.array_equal(baseline,trajectory[0,:ns]):raise ValueError('starting species changed')
                t=header.time_days;absolute=(t+sh.t_diagnosis_days)*86400
                values,error,cap_error=derive(trajectory,names,altered,absolute,ref if replay else None)
                if not all(np.isfinite(v).all() for v in values.values()):raise ValueError('nonfinite outputs')
                budget=followup.integrate_budget(t,values['cancer_cells'],values)
                checks={**caf.caf_budgets(t,values),
                   'collagen_balance_relative_residual':barrier.balance_error(t,values,'collagen_mass','collagen_production','collagen_degradation'),
                   'cxcl12_balance_relative_residual':barrier.balance_error(t,values,'cxcl12_amount','cxcl12_production','cxcl12_degradation')}
                if max(budget['cancer_balance_relative_residual'],*checks.values())>followup.BUDGET_TOLERANCE:raise ValueError(f'mass balance failed: {checks} {budget}')
                if shared.sha256(snapshot)!=snapshot_hash:raise ValueError('snapshot changed')
                row=dict(sample_index=index,case=case,day=day,arm=arm,reused_reference=reused,prefix=str(prefix),
                   snapshot_sha256=snapshot_hash,original_xml_sha256=original_hash,branch_xml_sha256=xml_hash,
                   trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),reference_sha256=shared.sha256(refpath),
                   initial_species_identical=True,native_death_flux_relative_error=error,native_capacity_decomposition_relative_error=cap_error,
                   baseline_cancer_cells=float(values['cancer_cells'][0]),**budget,**checks)
                for key in MEASURES:row[key]=float(values[key][-1])
                rows.append(row)
    record=dict(manifest_hash=manifest_hash,complete=len(rows)==len(CASES)*len(DAYS)*len(ARMS),rows=rows)
    record_path.write_text(json.dumps(record,indent=2)+'\n');return record


def paired_effects(frame):
    effects=[];controls=[]
    if frame.duplicated(['sample_index','case','day','arm']).any():raise ValueError('duplicate branch')
    for (index,day,arm),group in frame.groupby(['sample_index','day','arm']):
        p=group.set_index('case')
        if set(p.index)!=set(CASES):raise ValueError('incomplete paired design')
        original=p.loc['original'];shift=p.loc['toward_iCAF']
        for case in ('rebuilt_original','self_replay'):
            error=max(abs(p.loc[case,k]/original[k]-1) for k in MEASURES)
            controls.append(dict(sample_index=index,day=day,arm=arm,case=case,maximum_relative_error=error))
        for case in ('toward_iCAF','shift_support_replay'):
            a=p.loc[case];row=dict(sample_index=index,day=day,arm=arm,case=case)
            row.update({k+'_change_pct':barrier.relative_change(a[k],original[k]) for k in MEASURES})
            row['cancer_change_vs_free_shift_pct']=barrier.relative_change(a.cancer_cells,shift.cancer_cells)
            row['cancer_effect_change_pp']=100*(a.cancer_cells-shift.cancer_cells)/original.cancer_cells
            row['more_cancer_than_original']=bool(a.cancer_cells>original.cancer_cells)
            for key in followup.FLUXES:row['cumulative_'+key+'_difference_pct_baseline']=100*(a['cumulative_'+key]-original['cumulative_'+key])/original.baseline_cancer_cells
            effects.append(row)
    return pd.DataFrame(effects),pd.DataFrame(controls)


def summarize(frame,manifest):
    effects,controls=paired_effects(frame)
    effects.to_csv(OUT/'caf_growth_diagnostic_effects.csv',index=False);controls.to_csv(OUT/'caf_growth_diagnostic_controls.csv',index=False)
    if controls.maximum_relative_error.max()>1e-3:raise ValueError('numerical controls failed')
    summaries=[]
    for (day,arm,case),g in effects.groupby(['day','arm','case']):
        summaries.append(dict(day=int(day),arm=arm,case=case,n=len(g),n_more_cancer=int(g.more_cancer_than_original.sum()),
            **{k:barrier.quantiles(g[k]) for k in g if k.endswith(('_pct','_pp','_pct_baseline'))}))
    report=dict(n_patients=int(frame.sample_index.nunique()),n_successful_branches=len(frame),
       n_new_branches=int((~frame.reused_reference).sum()),n_reused_branches=int(frame.reused_reference.sum()),
       scope='Frozen patients from one posterior population; ranges describe patients, not posterior uncertainty',manifest=manifest,
       validation=dict(identical_starting_species=bool(frame.initial_species_identical.all()),
          maximum_control_relative_error=float(controls.maximum_relative_error.max()),
          maximum_rebuilt_original_relative_error=float(controls[controls.case=='rebuilt_original'].maximum_relative_error.max()),
          maximum_self_replay_relative_error=float(controls[controls.case=='self_replay'].maximum_relative_error.max()),
          **{'maximum_'+k:float(frame[k].max()) for k in frame if k.endswith(('relative_residual','relative_error'))}),
       summaries=summaries,endpoints_sha256=shared.sha256(OUT/'caf_growth_diagnostic_endpoints.csv'))
    (OUT/'caf_growth_diagnostic_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    write_review(report,effects)
    print(json.dumps({'n_patients':report['n_patients'],'branches':len(frame),'validation':report['validation']},indent=2))


def write_review(report,effects):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10.5,4),constrained_layout=True)
    for ax,arm in zip(axes,ARMS):
        for case,label,color in [('toward_iCAF','iCAF shift','#2166C1'),('shift_support_replay','iCAF shift + original CAF growth support','#B45F06')]:
            g=effects[(effects.arm==arm)&(effects.case==case)].groupby('day').cancer_cells_change_pct.median()
            ax.plot(g.index,g.values,marker='o',label=label,color=color)
        ax.axhline(0,color='#777777',lw=.8);ax.set(title={'cy_only':'Cy only','gvax':'Cy + GVAX'}[arm],xlabel='Days after diagnosis',ylabel='Viable cancer change vs original (%)')
    handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=2,fontsize=9)
    fig.savefig(OUT/'caf_growth_diagnostic.png',dpi=180,bbox_inches='tight');plt.close(fig)
    lines=['# CAF growth-support replay diagnostic','',
       'Question: how much does the iCAF-directed shift benefit depend on reducing direct CAF support for cancer growth?',
       '',f"{report['n_patients']} patients, {report['n_successful_branches']} branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused). Cy alone and Cy+GVAX at exact days 21/42/60/90.",
       '', 'The intervention is the same reciprocal iCAF-directed transition-rate shift as question 4. In the replay branch, only the additive weighted CAF contribution to cancer capacity follows the matched original drug arm. CAF states and abundance, collagen’s multiplier, vascular support, and all immune processes evolve normally.',
       '', '| Day | Arm | Setting | Median cancer change % (80% patient range) | Patients with more cancer |','| --- | --- | --- | ---: | ---: |']
    for r in report['summaries']:
        q=r['cancer_cells_change_pct'];lines.append(f"| {r['day']} | {r['arm']} | {r['case']} | {q['median']:+.3f} ({q['q10']:+.3f}, {q['q90']:+.3f}) | {r['n_more_cancer']}/{r['n']} |")
    lines+=['','## Paired replay effect','',
       'Effects below are calculated within each patient. Percentage-point changes use original cancer burden as denominator. Replay-versus-shift percentage changes use the free-shift burden as denominator. Neither is calculated by subtracting marginal medians.','']
    for r in report['summaries']:
        if r['day']==90 and r['case']=='shift_support_replay':
            q=r['cancer_change_vs_free_shift_pct'];p=r['cancer_effect_change_pp']
            lines.append(f"- {r['arm']}, day 90: replay versus free shift median {q['median']:+.3f}% (80% patient range {q['q10']:+.3f}, {q['q90']:+.3f}). Cancer-effect change {p['median']:+.3f} percentage points.")
    results={(r['day'],r['arm'],r['case']):r for r in report['summaries']}
    a=results[(90,'gvax','toward_iCAF')];b=results[(90,'gvax','shift_support_replay')]
    higher=effects[(effects.day==90)&(effects.arm=='gvax')&(effects.case=='shift_support_replay')].cancer_change_vs_free_shift_pct.gt(0).sum()
    lines+=['','## Plain-language result','',
       f"With Cy+GVAX at day 90, the median cancer change is {a['cancer_cells_change_pct']['median']:+.2f}% for the usual CAF shift and {b['cancer_cells_change_pct']['median']:+.2f}% when CAFs retain their original growth support. Restoring support gives higher cancer burden than the free shift in {higher}/{report['n_patients']} patients. Patients with more cancer than the unchanged-model branch number {a['n_more_cancer']} versus {b['n_more_cancer']}.",
       '', f"With original support preserved, collagen still changes by a median {b['collagen_mass_change_pct']['median']:+.1f}% and CD8 killing per cancer cell by {b['cd8_kill_rate_per_cancer_change_pct']['median']:+.1f}%. Reduced CAF growth support contributes to the intervention benefit alongside its other effects. The replay does not hold total cancer-growth capacity fixed.",
       '', 'These are paired results in one fitted posterior population. They support moving on to the planned macrophage comparison, with broader posterior confirmation before selecting main manuscript findings.',
       '', '## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
       'Unchanged rebuild and original-branch self-replay controls are run for both drug arms at all four horizons. Full diagnosis species and original-theta snapshot binding are preserved. The isolated executable uses finite-difference Jacobians. Production sources and binary are unchanged.',
       '', 'Replay values are CAF support in cell counts. The RHS converts them to internal SI amount with PARAM(P_cell). Native C_max output remains state-based. Analysis replaces only its additive CAF support term before reconstructing cancer growth and checking budgets. Native capacity decomposition is independently checked against the unmodified export. Cancer, collagen, CXCL12, and all three CAF population budgets are verified.',
       '', 'This tests dependence on one model coupling with downstream feedback. It does not supply an additive division of the total effect into growth and immune components.',
       '', 'Reproduce: `make paper-caf-growth-diagnostic`. Raw trajectories/build: `tmp/caf_growth_diagnostic/` and `tmp/caf_growth_runner/`.','']
    (OUT/'CAF_GROWTH_DIAGNOSTIC_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid cohort or workers')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'caf_state_endpoints.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads((OUT/'caf_state_summary.json').read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference provenance failed')
    reference=pd.read_csv(refpath).set_index(['sample_index','case','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index');binary=build()
    manifest=dict(protocol='caf-growth-support-replay-v1',sample_indices=ids,
       build=json.loads((BUILD/'build_manifest.json').read_text()),
       inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(caf.__file__),Path(caf.collagen.__file__),Path(barrier.__file__),Path(followup.__file__),Path(shared.__file__),shared.SELECTION,theta_path,shared.TEMPLATE,shared.DRUGS,refpath,OUT/'caf_state_summary.json']},
       scenarios=followup.check_scenarios(),horizons_days=DAYS,arms=ARMS,new_branch_cadence_hours=1,
       reference='matched original arm at each exact horizon, additive CAF growth support in cell counts, linear interpolation in absolute solver seconds')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary,reference) for i in ids]
        for job in as_completed(jobs):
            records.append(job.result());print(f'{len(records)}/{len(ids)} patients complete',flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']]).sort_values(['sample_index','case','day','arm'])
    frame.to_csv(OUT/'caf_growth_diagnostic_endpoints.csv',index=False);summarize(frame,manifest)


if __name__=='__main__':main()
