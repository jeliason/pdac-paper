"""Replay collagen's original growth restraint while reducing its production.

Matched arm references at each exact horizon, original snapshot binding,
rebuilt-original and self-replay controls, and integrated cancer budgets.
Raw C_max is the native state rule: correct only its collagen multiplier in
memory using the identical linear interpolation used by the diagnostic RHS.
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
from paper.analysis.experiments.stroma import collagen_vaccine_interaction as collagen
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_collagen_growth_runner import build,BUILD
OUT=shared.ROOT/'paper/analysis'
DATA=shared.ROOT/'tmp/collagen_growth_diagnostic'
CASES=('original','collagen_half','rebuilt_original','self_replay','half_replay')
ARMS=collagen.ARMS
DAYS=followup.DAYS
MEASURES=('cancer_cells','tumor_volume_ml','collagen_mass','functional_cd8','cd8_killing','cancer_proliferation','cancer_capacity','cd8_cancer_access')
ENV='PDAC_COLLAGEN_GROWTH_GATE_REFERENCE'


def corrected_capacity(raw_capacity,native_gate,times,reference):
    if np.any(np.asarray(native_gate)<=0):raise ValueError('positive native gate required')
    return raw_capacity/native_gate*np.interp(times,reference[:,0],reference[:,1])


def run_patient(index,params,manifest_hash,binary,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True)
    record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old.get('manifest_hash')==manifest_hash and old.get('complete'):
            if any(shared.sha256(Path(r['prefix']).with_suffix('.bin'))!=r['trajectory_sha256'] for r in old['rows']):raise ValueError('cached trajectory changed')
            return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=followup.DATA/str(index)/'diagnosis.qsth'
    snapshot_hash=shared.sha256(snapshot)
    snapshot_header=shared.QsthHeader.parse(snapshot)
    if snapshot_header.params_hash!=shared.wire_hash(original_hash):raise ValueError('snapshot binding failed')
    baseline=None;rows=[]
    for day in DAYS:
        for arm in ARMS:
            original=reference.loc[(index,'original',day,arm)]
            refprefix=Path(original.prefix)
            if shared.sha256(refprefix.with_suffix('.bin'))!=original.trajectory_sha256:raise ValueError('reference hash failed')
            rt,rh,rn,ns=followup.read_branch(refprefix)
            phi=rt[:,rn.index('phi_collagen')]
            phi50=params.get('phi_col_50_Kmax',followup.DEFAULTS['phi_col_50_Kmax'])
            gate=phi50/(phi+phi50)
            ref=np.column_stack(((rh.time_days+snapshot_header.t_diagnosis_days)*86400,gate))
            refpath=folder/f'{arm}_day{day}_growth_gate.tsv'
            np.savetxt(refpath,ref,fmt='%.17g')
            for case in CASES:
                half=case in ('collagen_half','half_replay')
                altered=collagen.intervention(params,.5 if half else 1.)
                replay=case in ('self_replay','half_replay')
                if case in ('original','collagen_half'):
                    source=reference.loc[(index,'production_50pct' if half else 'original',day,arm)]
                    prefix=Path(source.prefix)
                    if source.snapshot_sha256!=snapshot_hash or source.original_xml_sha256!=original_hash:raise ValueError('reused snapshot or parameter binding differs')
                    if shared.sha256(prefix.with_suffix('.bin'))!=source.trajectory_sha256:raise ValueError('reused trajectory changed')
                else:
                    prefix=folder/f'{case}__{arm}_day{day}'
                    xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(altered))
                    env=dict(os.environ);env.pop(ENV,None)
                    if replay:env[ENV]=str(refpath)
                    cmd=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),
                         '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
                         '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
                         '--t-end-days',str(day),'--min-cadence-hours','1','--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
                    result=subprocess.run(cmd,capture_output=True,text=True,timeout=300,env=env)
                    prefix.with_suffix('.log').write_text(result.stdout+result.stderr)
                    if result.returncode:raise RuntimeError(result.stderr[-1200:])
                trajectory,header,names,n_species=followup.read_branch(prefix)
                if abs(header.time_days[0])>1e-9 or abs(header.time_days[-1]-day)>1e-7:raise ValueError('incorrect horizon')
                if baseline is None:baseline=trajectory[0,:n_species].copy()
                if not np.array_equal(baseline,trajectory[0,:n_species]):raise ValueError('starting species changed')
                if shared.sha256(snapshot)!=snapshot_hash:raise ValueError('snapshot changed')
                corrected=trajectory.copy()
                if replay:
                    native_gate=phi50/(trajectory[:,names.index('phi_collagen')]+phi50)
                    j=names.index('C_max')
                    corrected[:,j]=corrected_capacity(trajectory[:,j],native_gate,(header.time_days+snapshot_header.t_diagnosis_days)*86400,ref)
                values,native_error=collagen.derive(corrected,names,altered)
                budget=followup.integrate_budget(header.time_days,values['cancer_cells'],values)
                if budget['cancer_balance_relative_residual']>followup.BUDGET_TOLERANCE:raise ValueError(f'cancer budget failed {budget}')
                rows.append(dict(sample_index=index,case=case,day=day,arm=arm,prefix=str(prefix),
                    snapshot_sha256=snapshot_hash,original_xml_sha256=original_hash,
                    branch_xml_sha256=hashlib.sha256(renderer.render(altered)).hexdigest(),
                    reference_sha256=shared.sha256(refpath),trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),
                    initial_species_identical=True,native_death_flux_relative_error=native_error,
                    **budget,**{k:float(values[k][-1]) for k in MEASURES},
                    baseline_cancer_cells=float(values['cancer_cells'][0])))
    record={'manifest_hash':manifest_hash,'complete':len(rows)==40,'rows':rows}
    record_path.write_text(json.dumps(record,indent=2)+'\n');return record


def summarize(frame,manifest):
    effects=[];controls=[]
    for (index,day,arm),group in frame.groupby(['sample_index','day','arm']):
        p=group.set_index('case');original=p.loc['original']
        if set(p.index)!=set(CASES):raise ValueError('incomplete paired design')
        for case in ('rebuilt_original','self_replay'):
            error=max(abs(p.loc[case,k]/original[k]-1) for k in MEASURES)
            controls.append(dict(sample_index=index,day=day,arm=arm,case=case,maximum_relative_error=error))
        for case in ('collagen_half','half_replay'):
            row=dict(sample_index=index,day=day,arm=arm,case=case)
            row.update({k+'_change_pct':100*(p.loc[case,k]/original[k]-1) for k in MEASURES})
            row['cancer_change_vs_full_reduction_pct']=100*(p.loc[case,'cancer_cells']/p.loc['collagen_half','cancer_cells']-1)
            row['more_cancer_than_original']=bool(p.loc[case,'cancer_cells']>original.cancer_cells)
            effects.append(row)
    controls=pd.DataFrame(controls);effects=pd.DataFrame(effects)
    controls.to_csv(OUT/'collagen_growth_diagnostic_controls.csv',index=False)
    effects.to_csv(OUT/'collagen_growth_diagnostic_effects.csv',index=False)
    if controls.maximum_relative_error.max()>1e-3:raise ValueError('numerical control failed')
    summaries=[]
    for (day,arm,case),group in effects.groupby(['day','arm','case']):
        row=dict(day=int(day),arm=arm,case=case,n=len(group),n_more_cancer=int(group.more_cancer_than_original.sum()))
        for k in group.select_dtypes(include='number').columns.difference(['sample_index','day']):
            row[k]=dict(zip(['q10','median','q90'],np.quantile(group[k],[.1,.5,.9]).tolist()))
        summaries.append(row)
    report=dict(scope='60 frozen patients in one posterior population; patient ranges are not posterior uncertainty',
        n_patients=int(frame.sample_index.nunique()),n_branches=len(frame),n_new_branches=int(len(frame)*3/5),n_reused_branches=int(len(frame)*2/5),manifest=manifest,
        validation=dict(maximum_control_relative_error=float(controls.maximum_relative_error.max()),
          maximum_rebuilt_original_relative_error=float(controls[controls.case=='rebuilt_original'].maximum_relative_error.max()),
          maximum_self_replay_relative_error=float(controls[controls.case=='self_replay'].maximum_relative_error.max()),
          maximum_cancer_balance_relative_residual=float(frame.cancer_balance_relative_residual.max()),
          maximum_native_death_flux_relative_error=float(frame.native_death_flux_relative_error.max()),identical_initial_species=True),
        summaries=summaries,endpoints_sha256=shared.sha256(OUT/'collagen_growth_diagnostic_endpoints.csv'))
    # Describe remaining increased-burden patients without treating this
    # outcome-defined group as a baseline predictor or isolated mechanism.
    remaining=[]
    day90=frame[(frame.day==90)&(frame.arm=='gvax')].set_index(['sample_index','case'])
    a,b=day90.xs('half_replay',level='case'),day90.xs('original',level='case')
    mask=a.cancer_cells>b.cancer_cells
    for key in ('cancer_capacity','cumulative_cancer_proliferation','cumulative_cd8_killing','cumulative_macrophage_killing'):
        change=100*(a.loc[mask,key]/b.loc[mask,key]-1)
        remaining.append(dict(measure=key,n=int(mask.sum()),median_change_pct=float(change.median()),n_increased=int((change>0).sum())))
    report['remaining_increased_burden_group_day90_gvax_descriptive']=remaining
    (OUT/'collagen_growth_diagnostic_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    write_review(report,effects)
    print(json.dumps(report['validation'],indent=2))


def write_review(report,effects):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for ax,arm in zip(axes,ARMS):
        for case,label,color in [('collagen_half','50% collagen production','#B45F06'),('half_replay','50% production + original growth restraint','#2166C1')]:
            g=effects[(effects.arm==arm)&(effects.case==case)].groupby('day').cancer_cells_change_pct.median()
            ax.plot(g.index,g.values,marker='o',label=label,color=color)
        ax.axhline(0,color='#777777',lw=.8);ax.set(title={'cy_only':'Cy only','gvax':'Cy + GVAX'}[arm],xlabel='Days after diagnosis',ylabel='Viable cancer change vs original (%)')
    axes[0].legend(fontsize=8);fig.savefig(OUT/'collagen_growth_diagnostic.png',dpi=180);plt.close(fig)
    lines=['# Collagen growth-constraint replay diagnostic','',
      'We halve myCAF collagen production and replay only the collagen multiplier of cancer growth capacity from each patient’s original matched drug arm. Other growth-capacity factors, collagen, immune access and feedback evolve freely.',
      '',f"{report['n_patients']} patients, {report['n_branches']} branches including reused original/full-reduction branches. Four exact horizons: 21, 42, 60 and 90 days.",'',
      '| Day | Arm | Setting | Cancer change, median % (80% patient range) | Patients with more cancer |','| --- | --- | --- | ---: | ---: |']
    for r in report['summaries']:
        q=r['cancer_cells_change_pct'];lines.append(f"| {r['day']} | {r['arm']} | {r['case']} | {q['median']:+.3f} ({q['q10']:+.3f}, {q['q90']:+.3f}) | {r['n_more_cancer']}/{r['n']} |")
    results={(r['day'],r['arm'],r['case']):r for r in report['summaries']}
    result=lambda arm,case:results[(90,arm,case)]
    g,h=result('gvax','collagen_half'),result('gvax','half_replay')
    c,d=result('cy_only','collagen_half'),result('cy_only','half_replay')
    n=report['n_patients']
    better=effects[(effects.day==90)&(effects.case=='half_replay')].cancer_change_vs_full_reduction_pct.lt(0).sum()
    remaining={r['measure']:r for r in report['remaining_increased_burden_group_day90_gvax_descriptive']}
    lines+=['','## Takeaway','',
      f"Preserving the original collagen growth restraint improves cancer control in {better}/{2*n} patient-arm pairs at day 90. Under Cy+GVAX, the median cancer change shifts from {g['cancer_cells_change_pct']['median']:+.2f}% to {h['cancer_cells_change_pct']['median']:+.2f}%. The paired replay-versus-full-reduction difference is a median {h['cancer_change_vs_full_reduction_pct']['median']:+.2f}%.",
      '', f"Patients with increased cancer burden fall from {g['n_more_cancer']}/{n} to {h['n_more_cancer']}/{n} under Cy+GVAX and from {c['n_more_cancer']}/{n} to {d['n_more_cancer']}/{n} under Cy alone. This establishes a partial offset through collagen's direct growth-capacity multiplier.",
      '', f"In the {h['n_more_cancer']} remaining increased-burden Cy+GVAX patients, the median total growth-capacity change is {remaining['cancer_capacity']['median_change_pct']:+.2f}%, and cumulative macrophage killing changes by a median {remaining['cumulative_macrophage_killing']['median_change_pct']:+.2f}%. Cumulative CD8 killing increases in {remaining['cumulative_cd8_killing']['n_increased']} of these patients. These are descriptive feedback changes in an outcome-defined group, not additional isolated pathway effects.",
      '', f'The immediate next experiment is the planned CAF-state comparison, which changes growth support as well as stromal and immune effects. Findings here describe the frozen {n}-patient pilot in one posterior population.',
      '', '## Verification','',json.dumps(report['validation'],indent=2),'',
       'Controls rebuild the unchanged model and replay its own original gate in both drug arms at all four horizons. References use linear interpolation in absolute solver seconds. An isolated executable changes one RHS multiplier and uses finite-difference Jacobians. Production sources and binary are unchanged.',
       '', 'The raw simulator C_max output retains its native state-based rule. Analysis replaces only that rule’s collagen multiplier with the same replay interpolation before computing growth fluxes and cancer mass balance. All raw files and original snapshot bindings are preserved.',
       '', 'This is a route-specific intervention with dynamic feedback. Its difference from the full reduction is not an additive decomposition of immune and growth contributions.',
       '', 'Reproduce: make paper-collagen-growth-diagnostic','']
    (OUT/'COLLAGEN_GROWTH_DIAGNOSTIC_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid run size')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    refpath=OUT/'collagen_vaccine_endpoints.csv'
    if json.loads((OUT/'collagen_vaccine_summary.json').read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference provenance failed')
    reference=pd.read_csv(refpath).set_index(['sample_index','case','day','arm'])
    binary=build();theta=pd.read_csv(theta_path).set_index('sample_index')
    manifest=dict(protocol='collagen-growth-replay-v1',sample_indices=ids,
        build=json.loads((BUILD/'build_manifest.json').read_text()),
        inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(collagen.__file__),Path(followup.__file__),shared.SELECTION,theta_path,shared.TEMPLATE,shared.DRUGS,refpath]},
        scenarios=followup.check_scenarios(),reference='matched original arm, separately for each exact horizon',raw_capacity_policy='native export corrected in analysis using same replay interpolation')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True,exist_ok=True);(DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary,reference) for i in ids]
        for job in as_completed(jobs):
            records.append(job.result());print(f'{len(records)}/{len(ids)} patients complete',flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']]).sort_values(['sample_index','day','arm','case'])
    frame.to_csv(OUT/'collagen_growth_diagnostic_endpoints.csv',index=False);summarize(frame,manifest)


if __name__=='__main__':main()
