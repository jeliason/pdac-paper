"""Enlarge the progenitor density limit and measure added-nivolumab benefit.

Capacity expansion is applied after the identical diagnosis state. More P
cells must form through the model's functional-to-P routes, not an external
cell injection. Both nivolumab interaction and net treated outcomes are kept.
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
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_pex_space_runner import build,BUILD
OUT=shared.ROOT/'paper/analysis';DATA=shared.ROOT/'tmp/progenitor_supply_experiment'
CASES={'original':1.,'capacity_2x':2.,'capacity_5x':5.,'capacity_10x':10.,'capacity_25x':25.}
ARMS=pex.ARMS;DAYS=pex.DAYS;PARAMETER='rho_pex_max'
MEASURES=('functional_cd8','progenitor_cd8','terminal_cd8','combined_exhausted','total_cd8','cd8_treg','cancer_cells','tumor_volume_ml','natural_space','reinvigoration','pex_inflow','cd8_killing','cd8_kill_rate_per_cancer','cancer_proliferation')


def intervention(params,factor):
    if factor not in CASES.values() or not np.isfinite(params[PARAMETER]) or params[PARAMETER]<=0:raise ValueError('invalid progenitor-capacity intervention')
    altered=dict(params);altered[PARAMETER]*=factor
    if {k for k in params if params[k]!=altered[k]}!=({PARAMETER} if factor!=1 else set()):raise ValueError('unintended parameter change')
    return altered


def run_branch(binary,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence):
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash) or shared.sha256(snapshot)!=snapshot_hash:raise ValueError('original snapshot binding failed')
    env=dict(os.environ);env.pop(pex.ENV,None)
    # Deliberately changed XML: manually verify original binding above and omit
    # CLI params-hash. The original snapshot header is never changed.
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
    rows=[];initial=None
    for case,factor in CASES.items():
        changed=intervention(params,factor);xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(changed));xml_hash=shared.sha256(xml)
        for day in DAYS:
            for arm in ARMS:
                reuse=case=='original';ref=reference.loc[(index,day,arm)] if reuse else None
                prefix=Path(ref.prefix) if reuse else folder/f'{case}__{arm}_day{day}'
                if reuse and (ref.xml_sha256!=xml_hash or ref.snapshot_sha256!=snapshot_hash or shared.sha256(prefix.with_suffix('.bin'))!=ref.trajectory_sha256):raise ValueError('reference mismatch')
                cadence=.05
                for attempt in range(2):
                    if not reuse:run_branch(binary,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence)
                    raw,header,names,ns=followup.read_branch(prefix);t=header.time_days
                    if abs(t[0])>1e-9 or abs(t[-1]-day)>1e-7:raise ValueError('wrong exact horizon')
                    if initial is None:initial=raw[0,:ns].copy()
                    if not np.array_equal(initial,raw[0,:ns]):raise ValueError('diagnosis species changed')
                    v,error=pex.derive(raw,names,changed,(t+sh.t_diagnosis_days)*86400)
                    budget=followup.integrate_budget(t,v['cancer_cells'],v);lineage=pex.lineage_budgets(t,v)
                    if max(budget['cancer_balance_relative_residual'],*lineage.values())<followup.BUDGET_TOLERANCE:break
                    if reuse or attempt:raise ValueError(f'budget failed {budget} {lineage}')
                    cadence=1e-6
                if not all(np.isfinite(x).all() for x in v.values()):raise ValueError('nonfinite output')
                if v['natural_space'].min() < -1e-5:raise ValueError('negative available-space factor')
                r=dict(sample_index=index,case=case,factor=factor,arm=arm,day=day,reused_reference=reuse,prefix=str(prefix),
                  original_xml_sha256=original_hash,branch_xml_sha256=xml_hash,snapshot_sha256=snapshot_hash,
                  trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),initial_species_identical=True,
                  native_death_flux_relative_error=error,minimum_available_space=float(v['natural_space'].min()),
                  rho_pex_max=changed[PARAMETER],**budget,**lineage)
                for k in MEASURES:r[k]=float(v[k][-1]);r[k+'__day6']=float(np.interp(6,t,v[k]));r[k+'__diagnosis']=float(v[k][0])
                r['progenitor_fraction_cd8_day6']=r['progenitor_cd8__day6']/r['total_cd8__day6']
                r['progenitor_density_day6']=r['progenitor_cd8__day6']/r['tumor_volume_ml__day6']
                r['capacity_occupancy_day6']=r['progenitor_cd8__day6']/(changed[PARAMETER]*r['tumor_volume_ml__day6']+1)
                grid=np.r_[6.,t[(t>6)&(t<day)],float(day)]
                for k in ('reinvigoration','pex_inflow','functional_cd8','cd8_killing'):
                    r['integrated_'+k+'_day6_end']=float(np.trapezoid(np.interp(grid,t,v[k]),grid))
                rows.append(r)
    r=dict(manifest_hash=manifest_hash,complete=len(rows)==len(CASES)*len(ARMS)*len(DAYS),rows=rows)
    record_path.write_text(json.dumps(r,indent=2)+'\n');return r


def compare(frame):
    effects=[];interaction=[]
    if frame.duplicated(['sample_index','case','arm','day']).any():raise ValueError('duplicate branch')
    for (index,day),g in frame.groupby(['sample_index','day']):
        p=g.set_index(['case','arm'])
        if set(p.index)!={(case,arm) for case in CASES for arm in ARMS}:raise ValueError('incomplete paired design')
        for case in CASES:
            for arm in ARMS:
                a,b=p.loc[(case,arm)],p.loc[('original',arm)]
                row=dict(sample_index=index,case=case,day=int(day),arm=arm)
                for k in MEASURES:row[k+'_change_pct']=barrier.relative_change(a[k],b[k])
                row['progenitor_day6_fold']=a.progenitor_cd8__day6/b.progenitor_cd8__day6
                row['progenitor_fraction_cd8_day6_pct']=100*a.progenitor_fraction_cd8_day6
                row['functional_day6_change_pct']=barrier.relative_change(a.functional_cd8__day6,b.functional_cd8__day6)
                row['capacity_occupancy_day6_pct']=100*a.capacity_occupancy_day6
                row['at_least_20pct_fewer_cancer']=bool(a.cancer_cells<=.8*b.cancer_cells)
                effects.append(row)
            a,b=p.loc[(case,'gvax')],p.loc[(case,'nivo')];a0,b0=p.loc[('original','gvax')],p.loc[('original','nivo')]
            row=dict(sample_index=index,case=case,day=int(day))
            for k in ('cancer_cells','functional_cd8','progenitor_cd8','combined_exhausted'):
                row[k+'_nivo_change_pct']=barrier.relative_change(b[k],a[k])
                row[k+'_nivo_effect_change_pp']=barrier.relative_change(b[k],a[k])-barrier.relative_change(b0[k],a0[k])
            row['cancer_nivo_additive_interaction_pct_diagnosis']=100*((b.cancer_cells-a.cancer_cells)-(b0.cancer_cells-a0.cancer_cells))/a.cancer_cells__diagnosis
            interaction.append(row)
    return pd.DataFrame(effects),pd.DataFrame(interaction)


def summarize(frame,manifest):
    effects,interaction=compare(frame)
    effects.to_csv(OUT/'progenitor_supply_effects.csv',index=False);interaction.to_csv(OUT/'progenitor_supply_nivo_effects.csv',index=False)
    summaries={};isummaries={}
    for (case,arm,day),g in effects.groupby(['case','arm','day']):
        summaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k.endswith(('_pct','_fold'))}
        summaries[case][arm][str(day)]['n_at_least_20pct_fewer_cancer']=int(g.at_least_20pct_fewer_cancer.sum())
    for (case,day),g in interaction.groupby(['case','day']):isummaries.setdefault(case,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k not in ('sample_index','case','day')}
    validation=dict(identical_starting_species=bool(frame.initial_species_identical.all()),
      minimum_available_space=float(frame.minimum_available_space.min()),
      **{'maximum_'+k:float(frame[k].max()) for k in frame if k.endswith(('relative_residual','relative_error'))})
    report=dict(n_patients=int(frame.sample_index.nunique()),n_successful_branches=len(frame),n_new_branches=int((~frame.reused_reference).sum()),n_reused_branches=int(frame.reused_reference.sum()),
      scope='60 frozen patients from posterior population 60. Capacity expansion is a diagnostic parameter change, not direct cell addition or a drug dose.',
      manifest=manifest,validation=validation,effects=summaries,nivo_effects=isummaries,endpoints_sha256=shared.sha256(OUT/'progenitor_supply_endpoints.csv'))
    (OUT/'progenitor_supply_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');write_review(report);plot(effects,interaction)
    print(json.dumps({'branches':len(frame),'validation':validation},indent=2))


def write_review(report):
    lines=['# Larger progenitor reservoir and nivolumab','',
      'Increase rho_pex_max after the original diagnosis snapshot by 2×, 5×, 10× or 25×. The pool must form through existing functional-to-progenitor transitions. No cells are injected and all other parameters remain original. Both GVAX-only and added-nivolumab arms receive the same capacity change.',
      '',f"{report['n_patients']} frozen patients, {report['n_successful_branches']} branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused). Exact days 21/42/60/90. The unchanged model uses the validated rebuilt-original controls from the space-replay experiment. The same isolated runner, with replay disabled and one-hour maximum solver step, runs enlarged-capacity branches.",
      '', '## Achieved pool and net treated outcome','',
      'Net cancer effects compare altered-capacity nivolumab with original-capacity nivolumab. Added-nivolumab effects in the next table use each setting’s own GVAX control. These answer different questions.',
      '', '| Capacity factor | Day | Day-6 progenitor fold | Day-6 progenitor / total CD8 % | Day-6 functional change % | Net nivolumab cancer change % | Patients with ≥20% less cancer |',
      '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case,factor in CASES.items():
        for day in (21,90):
            g=report['effects'][case]['nivo'][str(day)]
            keys=['progenitor_day6_fold','progenitor_fraction_cd8_day6_pct','functional_day6_change_pct','cancer_cells_change_pct']
            lines.append(f'| {factor:g} | {day} | '+' | '.join(f"{g[k]['median']:+.3f}" for k in keys)+f" | {g['n_at_least_20pct_fewer_cancer']}/{report['n_patients']} |")
    lines+=['','## Added nivolumab effect','',
      '| Capacity factor | Day | Cancer % | Functional CD8 % | Exhausted count % | Change in cancer effect, pp |','| --- | ---: | ---: | ---: | ---: | ---: |']
    for case,factor in CASES.items():
        for day in (21,90):
            g=report['nivo_effects'][case][str(day)]
            keys=['cancer_cells_nivo_change_pct','functional_cd8_nivo_change_pct','combined_exhausted_nivo_change_pct','cancer_cells_nivo_effect_change_pp']
            lines.append(f'| {factor:g} | {day} | '+' | '.join(f"{g[k]['median']:+.3f}" for k in keys)+' |')
    lines+=['','## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
      'All starting diagnosis species are identical. Original-theta snapshot bindings and hashes are checked before intentionally changed XMLs are loaded. Snapshots are not retagged. Cancer and all three CD8 population budgets are checked. The prior half/double unused-headroom experiment changed only the small remaining space and did not test these full-capacity multipliers.',
      '', 'Reproduce: `make paper-progenitor-supply`. Raw trajectories: `tmp/progenitor_supply_experiment/`. Calibration and source interpretation: `PROGENITOR_POOL_AUDIT.md`.', '']
    (OUT/'PROGENITOR_SUPPLY_REVIEW.md').write_text('\n'.join(lines))


def plot(effects,interaction):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(13,4.3),constrained_layout=True)
    labels=[]
    for case,factor in CASES.items():
        if case=='original':continue
        color={'capacity_2x':'#558D55','capacity_5x':'#B45F06','capacity_10x':'#2166C1','capacity_25x':'#9B5555'}[case]
        g=effects[(effects.case==case)&(effects.arm=='nivo')].groupby('day').median(numeric_only=True)
        v=interaction[interaction.case==case].groupby('day').median(numeric_only=True)
        axes[0].plot(g.index,g.progenitor_day6_fold,marker='o',label=f'Capacity {factor:g}×',color=color)
        axes[1].plot(v.index,v.cancer_cells_nivo_change_pct,marker='o',color=color)
        axes[2].plot(g.index,g.cancer_cells_change_pct,marker='o',color=color)
    for ax,title,y in zip(axes,['A  Pool before nivolumab','B  Added nivolumab effect','C  Net treated cancer outcome'],['Progenitor count / original at day 6','Cancer change vs matched GVAX (%)','Cancer change vs original nivolumab (%)']):
        ax.set(title=title,xlabel='Days after diagnosis',ylabel=y)
    for ax in axes[1:]:ax.axhline(0,color='#aaaaaa',lw=.8)
    h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='outside lower center',ncol=4,fontsize=9)
    fig.savefig(OUT/'progenitor_supply.png',dpi=180,bbox_inches='tight');plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid run size')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'pex_space_endpoints.csv';summary=OUT/'pex_space_summary.json'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads(summary.read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference provenance failed')
    refs=pd.read_csv(refpath);reference=refs[refs.case=='rebuilt_original'].set_index(['sample_index','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index');binary=build()
    manifest=dict(protocol='progenitor-capacity-supply-v1',population_id=selection['population_id'],sample_indices=ids,cases=CASES,arms=ARMS,horizons_days=DAYS,
      build=json.loads((BUILD/'build_manifest.json').read_text()),
      inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(pex.__file__),Path(followup.__file__),Path(shared.__file__),Path(barrier.__file__),Path(barrier.collagen.__file__),shared.SELECTION,shared.TEMPLATE,shared.DRUGS,theta_path,refpath,summary]},
      scenarios=followup.check_scenarios(),new_branch_min_cadence_hours=.05,solver_max_step_seconds=3600,
      interpretation='Capacity expansion from diagnosis, not direct cell addition. Compare actual pool at day 6, added-nivolumab interaction, and net treated outcome.')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary,reference) for i in ids]
        for job in as_completed(jobs):records.append(job.result());print(f'{len(records)}/{len(ids)} patients complete',flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']]).sort_values(['sample_index','case','day','arm'])
    frame.to_csv(OUT/'progenitor_supply_endpoints.csv',index=False);summarize(frame,manifest)


if __name__=='__main__':main()
