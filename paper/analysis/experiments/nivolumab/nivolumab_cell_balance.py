"""Follow nivolumab cell and cancer balances in saved space-replay trajectories.

No new simulations. Counts and fluxes are reconstructed with the actual replay
gate. Aggregate balances describe pool changes, not fates of labeled cells.
"""
from __future__ import annotations
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.experiments.nivolumab import pex_space_diagnostic as experiment
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.native import run_pex_counterfactuals as shared
OUT=shared.ROOT/'paper/analysis'
CASES=('rebuilt_original','space_replay')
# Signed terms in dE/dt. Transfers to P and X are not cell death.
E_TERMS={'basal_growth':('effector_basal_growth',1),'vaccine_growth':('effector_vaccine_growth',1),
 'entry':('effector_entry',1),'spontaneous_return':('progenitor_reflux',1),
 'reinvigoration':('reinvigoration',1),'death':('effector_death',-1),
 'new_exhaustion':('pex_inflow',-1),'terminal_transfer':('effector_clearance',-1)}
C_TERMS={'production':('cancer_proliferation',1),'natural_death':('natural_death',-1),
 'cd8_killing':('cd8_killing',-1),'macrophage_killing':('macrophage_killing',-1)}


def integrate(t,y,start,end):
    if start<t[0]-1e-9 or end>t[-1]+1e-9 or start>=end:raise ValueError('integration window outside saved trajectory')
    grid=np.r_[float(start),t[(t>start)&(t<end)],float(end)]
    return float(np.trapezoid(np.interp(grid,t,y),grid))


def balance_difference(treated,control,terms,state):
    scale=control[state+'_start']
    if scale<=0:raise ValueError('positive control pool required')
    result={key:100*sign*(treated['integrated_'+source]-control['integrated_'+source])/scale for key,(source,sign) in terms.items()}
    start=100*(treated[state+'_start']-control[state+'_start'])/scale
    end=100*(treated[state+'_end']-control[state+'_end'])/scale
    return result,dict(start_difference_pct=start,end_difference_pct=end,
       predicted_end_difference_pct=start+sum(result.values()),residual_pct=end-start-sum(result.values()))


def run():
    endpoint_path=OUT/'pex_space_endpoints.csv';summary_path=OUT/'pex_space_summary.json'
    source=json.loads(summary_path.read_text())
    if shared.sha256(endpoint_path)!=source['endpoints_sha256']:raise ValueError('source endpoint hash mismatch')
    theta_path=shared.ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(theta_path)!=source['manifest']['inputs'][str(theta_path)]:raise ValueError('parameter pool changed')
    theta=pd.read_csv(theta_path).set_index('sample_index')
    frame=pd.read_csv(endpoint_path);frame=frame[frame.case.isin(CASES)]
    ids=source['manifest']['sample_indices']
    if len(frame)!=len(ids)*len(CASES)*len(experiment.ARMS)*len(experiment.DAYS):raise ValueError('incomplete source design')
    rows=[]
    for n,(_,row) in enumerate(frame.iterrows(),1):
        index=int(row.sample_index);params=theta.loc[index].to_dict();prefix=Path(row.prefix)
        if shared.sha256(prefix.with_suffix('.bin'))!=row.trajectory_sha256:raise ValueError('raw trajectory changed')
        snapshot=followup.DATA/str(index)/'diagnosis.qsth';sh=shared.QsthHeader.parse(snapshot)
        if shared.sha256(snapshot)!=row.snapshot_sha256 or sh.params_hash!=shared.wire_hash(row.xml_sha256):raise ValueError('snapshot binding changed')
        refpath=experiment.DATA/str(index)/f'gvax_day{row.day}_space.tsv'
        if shared.sha256(refpath)!=row.reference_sha256:raise ValueError('replay reference changed')
        raw,header,names,ns=followup.read_branch(prefix);t=header.time_days
        if abs(t[0])>1e-9 or abs(t[-1]-row.day)>1e-7:raise ValueError('wrong horizon')
        ref=np.loadtxt(refpath) if row.case=='space_replay' else None
        v,error=experiment.derive(raw,names,params,(t+sh.t_diagnosis_days)*86400,ref)
        value=lambda k,day:float(np.interp(day,t,v[k]))
        par={**followup.DEFAULTS,**params}
        e,volume=v['functional_cd8'],v['tumor_volume_ml']
        v['effector_baseline_death']=par['k_CD8_death']*e
        v['effector_crowding_death']=par['k_CD8_death']*e*e/(par['rho_CD8_crowd']*volume+par['cell'])
        if not np.allclose(v['effector_death'],v['effector_baseline_death']+v['effector_crowding_death'],rtol=1e-12):raise ValueError('functional death decomposition failed')
        start,end=6.,float(row.day)
        r=dict(sample_index=index,case=row.case,arm=row.arm,day=int(row.day),prefix=str(prefix),trajectory_sha256=row.trajectory_sha256)
        for state in ('functional_cd8','progenitor_cd8','terminal_cd8','combined_exhausted','cancer_cells'):
            r[state+'_start']=value(state,start);r[state+'_end']=value(state,end)
        for key in {*(x[0] for x in E_TERMS.values()),*(x[0] for x in C_TERMS.values()),'progenitor_differentiation','progenitor_death','terminal_death','effector_baseline_death','effector_crowding_death'}:
            r['integrated_'+key]=integrate(t,v[key],start,end)
        e0=r['functional_cd8_start'];c0=r['cancer_cells_start']
        r.update(progenitor_per_functional_start_pct=100*r['progenitor_cd8_start']/e0,
          exhausted_per_functional_start_pct=100*r['combined_exhausted_start']/e0,
          progenitor_share_exhausted_start_pct=100*r['progenitor_cd8_start']/r['combined_exhausted_start'],
          integrated_reinvigoration_pct_initial_functional=100*r['integrated_reinvigoration']/e0,
          integrated_cd8_killing_pct_production=100*r['integrated_cd8_killing']/r['integrated_cancer_proliferation'],
          integrated_all_killing_pct_production=100*(r['integrated_cd8_killing']+r['integrated_macrophage_killing'])/r['integrated_cancer_proliferation'],
          cumulative_production_pct_initial_cancer=100*r['integrated_cancer_proliferation']/c0,
          functional_exposure=integrate(t,v['functional_cd8'],start,end),
          functional_balance_error_pct_initial=100*(r['functional_cd8_end']-e0-sum(sign*r['integrated_'+k] for k,sign in E_TERMS.values()))/e0,
          cancer_balance_error_pct_initial=100*(r['cancer_cells_end']-c0-sum(sign*r['integrated_'+k] for k,sign in C_TERMS.values()))/c0)
        inputs=sum(r['integrated_'+k] for k in ('effector_basal_growth','effector_vaccine_growth','effector_entry','progenitor_reflux','reinvigoration'))
        r['reinvigoration_share_functional_inputs_pct']=100*r['integrated_reinvigoration']/inputs
        r['functional_control_growth_factor']=r['functional_cd8_end']/e0
        rows.append(r)
        if n%120==0:print(f'{n}/{len(frame)} saved branches processed',flush=True)
    branches=pd.DataFrame(rows);branches.to_csv(OUT/'nivolumab_cell_balance_branches.csv',index=False)
    effects=[];functional=[];cancer=[]
    for (index,case,day),g in branches.groupby(['sample_index','case','day']):
        p=g.set_index('arm')
        if set(p.index)!=set(experiment.ARMS):raise ValueError('incomplete treatment pair')
        a,b=p.loc['gvax'],p.loc['nivo']
        er,eb=balance_difference(b,a,E_TERMS,'functional_cd8');cr,cb=balance_difference(b,a,C_TERMS,'cancer_cells')
        base=dict(sample_index=index,case=case,day=int(day))
        functional.append({**base,**{'contribution_'+k+'_pct_initial_functional':x for k,x in er.items()},**eb})
        cancer.append({**base,**{'contribution_'+k+'_pct_initial_cancer':x for k,x in cr.items()},**cb})
        row={**base,
          'progenitor_per_functional_day6_pct':a.progenitor_per_functional_start_pct,
          'exhausted_per_functional_day6_pct':a.exhausted_per_functional_start_pct,
          'progenitor_share_exhausted_day6_pct':a.progenitor_share_exhausted_start_pct,
          'added_reinvigoration_pct_initial_functional':er['reinvigoration'],
          'reinvigoration_share_treated_functional_inputs_pct':b.reinvigoration_share_functional_inputs_pct,
          'control_functional_growth_factor':a.functional_control_growth_factor,
          'extra_exhaustion_per_extra_reinvigoration_pct':-100*er['new_exhaustion']/er['reinvigoration'],
          'extra_death_per_extra_reinvigoration_pct':-100*er['death']/er['reinvigoration'],
          'extra_baseline_death_pct_initial_functional':100*(b.integrated_effector_baseline_death-a.integrated_effector_baseline_death)/a.functional_cd8_start,
          'extra_crowding_death_pct_initial_functional':100*(b.integrated_effector_crowding_death-a.integrated_effector_crowding_death)/a.functional_cd8_start,
          'functional_quadrature_error_per_extra_reinvigoration_pct':100*abs(eb['residual_pct'])/abs(er['reinvigoration']),
          'added_proliferation_pct_initial_functional':er['basal_growth']+er['vaccine_growth'],
          'added_death_contribution_pct_initial_functional':er['death'],
          'added_exhaustion_contribution_pct_initial_functional':er['new_exhaustion'],
          'functional_endpoint_change_pct':barrier.relative_change(b.functional_cd8_end,a.functional_cd8_end),
          'functional_exposure_change_pct':barrier.relative_change(b.functional_exposure,a.functional_exposure),
          'combined_exhausted_change_pct':barrier.relative_change(b.combined_exhausted_end,a.combined_exhausted_end),
          'cancer_endpoint_change_pct':barrier.relative_change(b.cancer_cells_end,a.cancer_cells_end),
          'additional_cd8_killing_pct_control_production':100*(b.integrated_cd8_killing-a.integrated_cd8_killing)/a.integrated_cancer_proliferation,
          'additional_cd8_killing_pct_initial_cancer':-cr['cd8_killing'],
          'control_cd8_killing_pct_production':a.integrated_cd8_killing_pct_production,
          'control_combined_immune_killing_pct_production':a.integrated_all_killing_pct_production,
          'control_cancer_production_pct_initial':a.cumulative_production_pct_initial_cancer,
          'functional_balance_residual_pct_initial':eb['residual_pct'],
          'cancer_balance_residual_pct_initial':cb['residual_pct']}
        effects.append(row)
    effects=pd.DataFrame(effects);functional=pd.DataFrame(functional);cancer=pd.DataFrame(cancer)
    for stem,data in [('effects',effects),('functional_terms',functional),('cancer_terms',cancer)]:data.to_csv(OUT/f'nivolumab_cell_balance_{stem}.csv',index=False)
    replay_error=effects[effects.case=='space_replay'].functional_quadrature_error_per_extra_reinvigoration_pct
    if replay_error.max()>1:raise ValueError('saved replay curves insufficient to resolve the rescue balance')
    summaries={}
    for (case,day),g in effects.groupby(['case','day']):summaries.setdefault(case,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k not in ('sample_index','case','day')}
    term_summaries={}
    for name,data in [('functional',functional),('cancer',cancer)]:
        for (case,day),g in data.groupby(['case','day']):term_summaries.setdefault(name,{}).setdefault(case,{})[str(day)]={k:barrier.quantiles(g[k]) for k in g if k not in ('sample_index','case','day')}
    report=dict(n_patients=len(ids),n_processed_branches=len(branches),n_new_simulations=0,
      scope='Aggregate paired balances in 60 frozen patients from one posterior population. Terms are summarized after subtraction within each patient. These do not identify fates of individual reactivated cells.',
      window='day 6 immediately before nivolumab exposure through each exact endpoint',
      inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(experiment.__file__),Path(followup.__file__),Path(shared.__file__),Path(barrier.__file__),Path(barrier.collagen.__file__),endpoint_path,summary_path,theta_path]},
      validation=dict(all_raw_hashes_and_snapshot_bindings_verified=True,
        maximum_replay_quadrature_error_pct_extra_reinvigoration=float(replay_error.max()),
        maximum_original_quadrature_error_pct_extra_reinvigoration=float(effects[effects.case=='rebuilt_original'].functional_quadrature_error_per_extra_reinvigoration_pct.max()),
        maximum_functional_paired_balance_residual_pct_initial=float(effects.functional_balance_residual_pct_initial.abs().max()),
        maximum_cancer_paired_balance_residual_pct_initial=float(effects.cancer_balance_residual_pct_initial.abs().max())),
      summaries=summaries,term_summaries=term_summaries,
      output_hashes={p.name:shared.sha256(p) for p in OUT.glob('nivolumab_cell_balance_*.csv')})
    (OUT/'nivolumab_cell_balance_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    write_review(report);plot(effects,report)
    print(json.dumps(report['validation'],indent=2))


def write_review(report):
    lines=['# Nivolumab: cell supply, turnover, and cancer killing','',
      'Postprocessing only. No new simulations or parameter changes. Both unchanged rebuilt trajectories and progenitor-space replay are analyzed under Cy+GVAX and added nivolumab, at exact days 21/42/60/90.',
      'The window starts at day 6, the nivolumab dose boundary. All contrasts subtract each patient’s GVAX arm before summarizing. Signed functional-cell terms sum to the endpoint difference after accounting for any day-6 difference. Terminal transfer and renewed exhaustion are cell-state changes, not death.',
      '', '## Pool size and rescue','',
      '| Setting | Day | P / functional at day 6 % | P share of exhausted at day 6 % | Extra reinvigoration / day-6 functional % | Functional endpoint change % | Average functional count change % |',
      '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case,days in report['summaries'].items():
        for day,g in days.items():
            keys=['progenitor_per_functional_day6_pct','progenitor_share_exhausted_day6_pct','added_reinvigoration_pct_initial_functional','functional_endpoint_change_pct','functional_exposure_change_pct']
            lines.append(f'| {case} | {day} | '+' | '.join(f"{g[k]['median']:+.4f}" for k in keys)+' |')
    lines+=['','## Functional-cell balance','',
      'Contributions are percentage points of the GVAX functional-cell count at day 6. Positive means more functional cells with nivolumab. Medians of individual terms need not sum to the median endpoint effect. Full patient-level signed balances and residuals are in the CSV.',
      '', '| Setting | Day | Reinvigoration | Basal growth | Vaccine growth | Entry | Spontaneous return | Death | New exhaustion | Terminal transfer | Net endpoint difference |',
      '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case,days in report['term_summaries']['functional'].items():
        for day,g in days.items():
            keys=['contribution_'+k+'_pct_initial_functional' for k in ('reinvigoration','basal_growth','vaccine_growth','entry','spontaneous_return','death','new_exhaustion','terminal_transfer')]+['end_difference_pct']
            lines.append(f'| {case} | {day} | '+' | '.join(f"{g[k]['median']:+.4f}" for k in keys)+' |')
    lines+=['','## Cancer killing relative to growth','',
      '| Setting | Day | GVAX CD8 killing / production % | GVAX combined immune killing / production % | Extra CD8 killing / GVAX production % | Extra CD8 killing / day-6 cancer % | Cancer endpoint change % |',
      '| --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case,days in report['summaries'].items():
        for day,g in days.items():
            keys=['control_cd8_killing_pct_production','control_combined_immune_killing_pct_production','additional_cd8_killing_pct_control_production','additional_cd8_killing_pct_initial_cancer','cancer_endpoint_change_pct']
            lines.append(f'| {case} | {day} | '+' | '.join(f"{g[k]['median']:+.4f}" for k in keys)+' |')
    a=report['summaries']['rebuilt_original']['21'];b=report['summaries']['space_replay']['21'];z=report['summaries']['space_replay']['90']
    lines+=['','## Plain-language findings','',
      f"At day 6, the rescuable progenitor pool is a median {a['progenitor_per_functional_day6_pct']['median']:.2f}% of the functional CD8 pool. Progenitors are {a['progenitor_share_exhausted_day6_pct']['median']:.1f}% of the exhausted pool. In these equations only progenitors can be directly reinvigorated by nivolumab.",
      '', f"Reinvigoration supplies a median {b['reinvigoration_share_treated_functional_inputs_pct']['median']:.2f}% of all functional-cell input and proliferation through day 21 with space replay. The control functional pool grows a median {a['control_functional_growth_factor']['median']:.2f}-fold from day 6 to 21. The reactivated supply therefore remains small alongside the other sources of functional cells.",
      '', f"In the original model, additional exhaustion entry is a median {a['extra_exhaustion_per_extra_reinvigoration_pct']['median']:.1f}% of additional reinvigoration over days 6–21. With space replay that ratio is {b['extra_exhaustion_per_extra_reinvigoration_pct']['median']:.1f}%. Extra aggregate death becomes a larger offset later: its cumulative difference is a median {z['extra_death_per_extra_reinvigoration_pct']['median']:.1f}% of extra reinvigoration by day 90 under replay. These are ratios of aggregate flux differences, not survival fractions for rescued cells.",
      '', f"The average functional-cell count rises only {b['functional_exposure_change_pct']['median']:.2f}% through day 21 and {z['functional_exposure_change_pct']['median']:.2f}% through day 90 with replay. Extra CD8 killing amounts to {b['additional_cd8_killing_pct_control_production']['median']:.3f}% and {z['additional_cd8_killing_pct_control_production']['median']:.3f}% of matched-control cancer production over those windows. Typical cancer control remains small because the extra functional activity adds little killing compared with ongoing production.",
      '', 'The next mechanistic tests should challenge functional-cell supply/persistence and killing effectiveness against a prespecified cancer-control target. The pool-size and signed-balance findings do not themselves prove which therapeutic perturbation will produce substantial control.',
      '', '## Validation and interpretation limits','', '```json',json.dumps(report['validation'],indent=2),'```','',
      'The original-model flux accounting has larger relative quadrature error than the replay accounting, so its small net endpoint effect is not precisely attributed term by term. The replay balance error is verified below 1% of additional reinvigoration. Counts are not tagged by origin. These balances do not tell us the survival time or fate of a particular reactivated cell. They identify aggregate sources and offsetting changes. Cumulative rates may count repeated transitions by the same cell. Quadrature residuals are retained in the same units as each paired effect to expose the precision of small contrasts.',
      '', 'Reproduce: `make paper-nivolumab-cell-balance`. Original trajectories and replay references stay in `tmp/pex_space_diagnostic/`. All tabular outputs, source, summary and figure are tracked.', '']
    (OUT/'NIVOLUMAB_CELL_BALANCE_REVIEW.md').write_text('\n'.join(lines))


def plot(effects,report):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.2),constrained_layout=True)
    for case,label,color in [('rebuilt_original','Original model','#777777'),('space_replay','Original progenitor-space factor','#2166C1')]:
        g=effects[effects.case==case].groupby('day').median(numeric_only=True)
        axes[0].plot(g.index,g.functional_exposure_change_pct,marker='o',label=label,color=color)
        axes[1].plot(g.index,g.additional_cd8_killing_pct_control_production,marker='o',label=label,color=color)
    axes[0].set(title='A  Average functional CD8 count',ylabel='Added nivolumab effect (%)',xlabel='Days after diagnosis')
    axes[1].set(title='B  Additional CD8 cancer killing',ylabel='Extra killing / GVAX cancer production (%)',xlabel='Days after diagnosis')
    for ax in axes:ax.axhline(0,color='#aaaaaa',lw=.8)
    h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='outside lower center',ncol=2,fontsize=9)
    fig.savefig(OUT/'nivolumab_cell_balance.png',dpi=180,bbox_inches='tight');plt.close(fig)


if __name__=='__main__':run()
