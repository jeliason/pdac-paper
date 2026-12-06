"""Compare macrophage recruitment reduction and M2-to-M1 repolarization.

Frozen diagnosis states, Cy alone/Cy+GVAX, exact days 21/42/60/90.
Selective graded parameter changes with native macrophage population budgets,
collagen turnover, cancer growth/killing and paired vaccine effects.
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
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.native import run_pex_counterfactuals as shared
OUT=shared.ROOT/'paper/analysis';DATA=ROOT/'tmp/macrophage_experiment'
ARMS=collagen.ARMS;DAYS=followup.DAYS
CASES={'original':{},'collagen_half':{collagen.PARAMETER:.5},
       'recruitment_half':{'k_Mac_rec':.5},'recruitment_tenth':{'k_Mac_rec':.1},
       'M1_transition_2x':{'k_M1_pol':2.},'M1_transition_4x':{'k_M1_pol':4.}}
REUSED={'original':'original','collagen_half':'production_50pct'}
LABELS={'original':'Original','collagen_half':'Collagen production 50%',
        'recruitment_half':'Recruitment 50%','recruitment_tenth':'Recruitment 10%',
        'M1_transition_2x':'M2-to-M1 rate 2×','M1_transition_4x':'M2-to-M1 rate 4×'}
MEASURES=barrier.MEASURES+('macrophage_m1','macrophage_m2','macrophage_total',
       'm1_fraction','m2_fraction','mac_recruitment','mac_to_m1','mac_to_m2',
       'mac_death','mac_clearance','mac_density','collagen_degradation_mac',
       'collagen_degradation_background','collagen_degradation_per_mass','collagen_production','collagen_degradation',
       'il10_concentration','il12_concentration','tgfb_concentration','treg',
       'vascular_access','vascular_growth_support','central_cd8','phagocytosis_access',
       'mac_il12_source','mac_tgfb_source','mac_il10_source')


def intervention(params,case):
    if case not in CASES:raise ValueError('unknown macrophage intervention')
    changed=dict(params)
    for key,factor in CASES[case].items():
        if not np.isfinite(params[key]) or params[key]<=0:raise ValueError('positive original parameter required')
        changed[key]*=factor
    if {k for k in params if params[k]!=changed[k]}!=set(CASES[case]):raise ValueError('unintended parameter change')
    return changed


def macrophage_fluxes(c,p):
    """Cell/day flows; exported IFN-gamma is nM, response coefficient per pM.

    Recruitment enters M1. The native crowding factor is signed, so its value
    and minimum are recorded rather than silently clipping it.
    """
    m1,m2=c['V_T.Mac_M1'],c['V_T.Mac_M2'];v=c['V_T'];cancer=c['C_total']
    crowd=1-(m1+m2)/(p['rho_Mac_max']*v+p['cell'])
    recruitment=p['k_Mac_rec']*v*c['V_T.CCL2']/(c['V_T.CCL2']+p['CCL2_50'])*c['H_vasc']*crowd
    to_m2=p['k_M2_pol']*m1*c['phi_M2_skew']
    # The exported H_IL12 already includes the native pM threshold conversion.
    m1_gate=1-(1-c['H_IL12'])*np.maximum(0,1-p['k_IFNg_response']*1000*c['V_T.IFNg'])
    to_m1=p['k_M1_pol']*m2*m1_gate
    clear=p['k_cell_clear']*p['K_C2_recruit']/(cancer**2+p['K_C2_recruit'])
    d1,d2=p['k_Mac_death']*m1,p['k_Mac_death']*m2
    c1,c2=clear*m1,clear*m2
    return dict(mac_recruitment=recruitment,mac_recruitment_crowding=crowd,
       mac_to_m1=to_m1,mac_to_m2=to_m2,mac_m1_gate=m1_gate,
       mac_m1_death=d1,mac_m2_death=d2,mac_m1_clearance=c1,mac_m2_clearance=c2,
       mac_death=d1+d2,mac_clearance=c1+c2,
       mac_m1_net=recruitment-c1-d1-to_m2+to_m1,mac_m2_net=-c2-d2+to_m2-to_m1)


def derive(trajectory,names,params):
    values,native_error=barrier.derive(trajectory,names,params)
    c={name:trajectory[:,i] for i,name in enumerate(names)}
    p={**followup.DEFAULTS,**params};c['V_T']=values['tumor_volume_ml']
    values.update(macrophage_fluxes(c,p))
    m1,m2=c['V_T.Mac_M1'],c['V_T.Mac_M2'];total=m1+m2;v=c['V_T']
    mac_deg=p['k_MMP_M2']*m2/v*c['f_nascent']*values['collagen_mass']
    values.update(macrophage_total=total,m1_fraction=m1/total,m2_fraction=m2/total,
       mac_density=total/v,collagen_degradation_mac=mac_deg,
       collagen_degradation_background=p['k_col_deg']*values['collagen_mass'],
       collagen_degradation_per_mass=values['collagen_degradation']/values['collagen_mass'],
       il10_concentration=c['V_T.IL10'],il12_concentration=c['V_T.IL12'],
       tgfb_concentration=c['V_T.TGFb'],vascular_access=c['H_vasc'],
       vascular_growth_support=c['V_T.K_vasc'],central_cd8=c['V_C.CD8'],
       phagocytosis_access=(1-c['H_Mac_C'])*(1-c['H_IL10_phago']),
       mac_il12_source=1000*p['k_IL12_Msec']*m1,
       mac_tgfb_source=1000*p['f_active_TGFb']*p['k_TGFb_Msec']*m2,
       mac_il10_source=1000*p['k_IL10_sec']*m2)
    return values,native_error


def macrophage_budgets(t,values):
    result={}
    for name in ('m1','m2'):
        state=values['macrophage_'+name]
        gross=np.trapezoid(values['mac_to_m1']+values['mac_to_m2']+values['mac_'+name+'_death']+values['mac_'+name+'_clearance'],t)
        if name=='m1':gross+=np.trapezoid(abs(values['mac_recruitment']),t)
        residual=state[-1]-state[0]-np.trapezoid(values['mac_'+name+'_net'],t)
        result['mac_'+name+'_balance_relative_residual']=float(abs(residual)/max(abs(state[0]),abs(state[-1]),gross,1.))
    return result


def run_patient(index,params,manifest_hash,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True);record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old.get('manifest_hash')==manifest_hash and old.get('complete'):
            if any(shared.sha256(Path(r['prefix']).with_suffix('.bin'))!=r['trajectory_sha256'] for r in old['rows']):raise ValueError('cached trajectory changed')
            return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE);original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    source=followup.DATA/str(index)/'diagnosis.qsth';snapshot=folder/'diagnosis.qsth'
    if shared.QsthHeader.parse(source).params_hash!=shared.wire_hash(original_hash):raise ValueError('snapshot theta binding failed')
    shutil.copyfile(source,snapshot);snapshot_hash=shared.sha256(snapshot)
    rows=[];failures=[];initial=None
    for case in CASES:
        changed=intervention(params,case);xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(changed));xml_hash=shared.sha256(xml)
        for day in DAYS:
            for arm in ARMS:
                reused=case in REUSED
                ref=reference.loc[(index,REUSED[case],day,arm)] if reused else None
                prefix=Path(ref.prefix) if reused else folder/f'{case}__{arm}_day{day}'
                try:
                    cadence=int(ref.cadence_hours) if reused else 1
                    if reused:
                        if ref.snapshot_sha256!=snapshot_hash or ref.original_xml_sha256!=original_hash or ref.branch_xml_sha256!=xml_hash or shared.sha256(prefix.with_suffix('.bin'))!=ref.trajectory_sha256:raise ValueError('reused provenance differs')
                    for attempt in range(2):
                        trajectory,header,names,ns=(followup.read_branch(prefix) if reused else collagen.changed_branch(changed,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence))
                        t=header.time_days
                        if abs(t[0])>1e-9 or abs(t[-1]-day)>1e-7:raise ValueError('wrong exact horizon')
                        if initial is None:initial=trajectory[0,:ns].copy()
                        if not np.array_equal(initial,trajectory[0,:ns]):raise ValueError('starting species changed')
                        values,native_error=derive(trajectory,names,changed)
                        if not all(np.isfinite(v).all() for v in values.values()):raise ValueError('nonfinite derived output')
                        budget=followup.integrate_budget(t,values['cancer_cells'],values)
                        checks={**macrophage_budgets(t,values),
                           'collagen_balance_relative_residual':barrier.balance_error(t,values,'collagen_mass','collagen_production','collagen_degradation'),
                           'cxcl12_balance_relative_residual':barrier.balance_error(t,values,'cxcl12_amount','cxcl12_production','cxcl12_degradation')}
                        if max(budget['cancer_balance_relative_residual'],*checks.values())<=followup.BUDGET_TOLERANCE:break
                        if reused or attempt==1:raise ValueError(f'mass balance failed: {checks}, {budget}')
                        cadence=.25
                    row=dict(sample_index=index,case=case,arm=arm,day=day,reused_reference=reused,
                       initial_species_identical=True,snapshot_sha256=snapshot_hash,original_xml_sha256=original_hash,
                       branch_xml_sha256=xml_hash,trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),
                       prefix=str(prefix),cadence_hours=cadence,native_death_flux_relative_error=native_error,
                       minimum_recruitment_crowding=float(values['mac_recruitment_crowding'].min()),**budget,**checks)
                    for key,value in values.items():row[key]=float(value[-1]);row[key+'__baseline']=float(value[0])
                    for key in ('mac_recruitment','mac_to_m1','mac_to_m2','mac_death','mac_clearance','collagen_degradation_mac','collagen_degradation_background'):
                        row['cumulative_'+key]=float(np.trapezoid(values[key],t))
                    rows.append(row)
                except Exception as exc:failures.append(dict(sample_index=index,case=case,arm=arm,day=day,error=str(exc)))
    record=dict(sample_index=index,manifest_hash=manifest_hash,complete=len(rows)==len(CASES)*len(DAYS)*len(ARMS),rows=rows,failures=failures)
    record_path.write_text(json.dumps(record,indent=2)+'\n');return record


def compare(frame):
    if frame.duplicated(['sample_index','case','day','arm']).any():raise ValueError('duplicate branches')
    effects=[];vaccine=[]
    expected={(case,arm) for case in CASES for arm in ARMS}
    for (index,day),group in frame.groupby(['sample_index','day']):
        p=group.set_index(['case','arm'])
        if set(p.index)!=expected:continue
        for case in CASES:
            for arm in ARMS:
                a,b,col=(p.loc[(c,arm)] for c in (case,'original','collagen_half'))
                row=dict(sample_index=index,case=case,day=day,arm=arm,baseline_cancer_cells=b.cancer_cells__baseline)
                for key in MEASURES:row[key+'_change_pct']=barrier.relative_change(a[key],b[key])
                for key in ('m1_fraction','m2_fraction'):
                    row[key+'_change_pp']=100*(a[key]-b[key])
                row['cancer_change_vs_collagen_pct']=barrier.relative_change(a.cancer_cells,col.cancer_cells)
                for key in followup.FLUXES:
                    row['cumulative_'+key+'_difference_pct_baseline']=100*(a['cumulative_'+key]-b['cumulative_'+key])/b.cancer_cells__baseline
                effects.append(row)
            a,b=p.loc[(case,'gvax')],p.loc[(case,'cy_only')]
            a0,b0=p.loc[('original','gvax')],p.loc[('original','cy_only')]
            vaccine.append(dict(sample_index=index,case=case,day=day,
               vaccine_cancer_effect_pct=barrier.relative_change(a.cancer_cells,b.cancer_cells),
               vaccine_cancer_effect_change_pp=barrier.relative_change(a.cancer_cells,b.cancer_cells)-barrier.relative_change(a0.cancer_cells,b0.cancer_cells),
               vaccine_cancer_interaction_pct_baseline=100*((a.cancer_cells-b.cancer_cells)-(a0.cancer_cells-b0.cancer_cells))/a.cancer_cells__baseline))
    return pd.DataFrame(effects),pd.DataFrame(vaccine)


def validate(frame,reference):
    if not frame.initial_species_identical.all() or not frame.groupby('sample_index').snapshot_sha256.nunique().eq(1).all():raise ValueError('diagnosis mismatch')
    reference_errors=[];scaling_errors=[]
    baseline_keys=('cancer_cells','tumor_volume_ml','macrophage_m1','macrophage_m2','collagen_mass','functional_cd8')
    scaling={'mac_recruitment':'k_Mac_rec','mac_to_m1':'k_M1_pol','mac_to_m2':'k_M2_pol','collagen_production':collagen.PARAMETER}
    for (_,_,_),group in frame.groupby(['sample_index','day','arm']):
        original=group[group.case=='original'].iloc[0]
        for _,row in group.iterrows():
            for key in baseline_keys:
                if row[key+'__baseline']!=original[key+'__baseline']:raise ValueError('baseline quantity changed')
            for measure,param in scaling.items():
                expected=original[measure+'__baseline']*CASES[row.case].get(param,1.)
                scaling_errors.append(abs(row[measure+'__baseline']-expected)/max(abs(expected),1e-12))
            if row.reused_reference:
                ref=reference.loc[(row.sample_index,REUSED[row.case],row.day,row.arm)]
                for key in ('cancer_cells','tumor_volume_ml','functional_cd8','collagen_mass','cd8_entry_access'):
                    reference_errors.append(abs(row[key]-ref[key])/max(abs(ref[key]),1e-12))
    if max(scaling_errors)>1e-9 or max(reference_errors)>1e-9:raise ValueError('source scaling or reference control failed')
    return dict(identical_starting_species=True,reused_endpoint_checks=len(reference_errors),
       maximum_reused_endpoint_relative_error=max(reference_errors),maximum_initial_flux_scaling_relative_error=max(scaling_errors),
       minimum_recruitment_crowding=float(frame.minimum_recruitment_crowding.min()),
       n_branches_with_negative_recruitment_crowding=int((frame.minimum_recruitment_crowding<0).sum()),
       **{'maximum_'+key:float(frame[key].max()) for key in frame if key.endswith('relative_residual') or key.endswith('relative_error')})


def summarize(frame,records,manifest,reference,n):
    effects,vaccine=compare(frame)
    effects.to_csv(OUT/'macrophage_effects.csv',index=False);vaccine.to_csv(OUT/'macrophage_vaccine_effects.csv',index=False)
    summaries={};vsummaries={}
    for (case,arm,day),group in effects.groupby(['case','arm','day']):
        summaries.setdefault(case,{}).setdefault(arm,{})[str(day)]={key:barrier.quantiles(group[key]) for key in group if key.endswith(('_pct','_pp','_pct_baseline'))}
        summaries[case][arm][str(day)]['n_cancer_increased']=int((group.cancer_cells_change_pct>0).sum())
    for (case,day),group in vaccine.groupby(['case','day']):
        vsummaries.setdefault(case,{})[str(day)]={k:barrier.quantiles(group[k]) for k in group if k.endswith(('_pct','_pp','_baseline'))}
    report=dict(manifest=manifest,n_requested=n,n_complete_patients=sum(r['complete'] for r in records),
       n_successful_branches=len(frame),n_reused_branches=int(frame.reused_reference.sum()),n_new_branches=int((~frame.reused_reference).sum()),
       failures=[x for r in records for x in r['failures']],validation=validate(frame,reference),
       effects=summaries,vaccine_effects=vsummaries,scope='Frozen patients from one posterior population; ranges describe patients, not posterior uncertainty',
       endpoints_sha256=shared.sha256(OUT/'macrophage_endpoints.csv'))
    (OUT/'macrophage_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    write_review(report,n);plot(effects,n)
    print(json.dumps({k:report[k] for k in ('n_complete_patients','n_successful_branches','n_new_branches','failures','validation')},indent=2))


def write_review(report,n):
    lines=['# Macrophage recruitment versus repolarization','',
       'Question: does reducing macrophage recruitment differ from increasing M2-to-M1 conversion through killing, suppression and collagen turnover?',
       '',f"{n} patients, {report['n_successful_branches']} branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused). {report['n_complete_patients']} complete patients.",
       'Same original diagnosis states, Cy alone/Cy+GVAX, exact days 21/42/60/90.',
       '', 'Recruitment coefficients are original, 50%, or 10%. The M2-to-M1 coefficient is original, 2×, or 4×. Other parameters stay original. Recruitment enters the M1 compartment in the native model. Cell-state feedback remains free to respond.',
       'These are parameter interventions with different achieved abundance and composition effects, not matched drug doses. Collagen-half branches are retained as an established reference.',
       '', '## Day-90 effects','',
       'Medians of paired patient changes relative to each unchanged-model drug arm.',
       '', '| Intervention | Arm | Total macrophages % | M1 % | M2 % | Collagen % | Macrophage killing % | CD8 killing per cancer cell % | Cancer % | Patients with more cancer |',
       '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case in CASES:
        if case=='original':continue
        for arm in ARMS:
            g=report['effects'][case][arm]['90']
            keys=['macrophage_total_change_pct','macrophage_m1_change_pct','macrophage_m2_change_pct','collagen_mass_change_pct','macrophage_killing_change_pct','cd8_kill_rate_per_cancer_change_pct','cancer_cells_change_pct']
            lines.append('| '+LABELS[case]+' | '+arm+' | '+' | '.join(f"{g[k]['median']:+.3f}" for k in keys)+f" | {g['n_cancer_increased']}/{n} |")
    lines+=['','## Matrix and growth','',
       '| Intervention | Arm | M2 collagen degradation % | Total collagen degradation % | Collagen production % | Growth capacity % | Cancer proliferation % | Total tumor volume % |',
       '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case in CASES:
        if case=='original':continue
        for arm in ARMS:
            g=report['effects'][case][arm]['90']
            keys=['collagen_degradation_mac_change_pct','collagen_degradation_change_pct','collagen_production_change_pct','cancer_capacity_change_pct','cancer_proliferation_change_pct','tumor_volume_ml_change_pct']
            lines.append('| '+LABELS[case]+' | '+arm+' | '+' | '.join(f"{g[k]['median']:+.3f}" for k in keys)+' |')
    lines+=['','## Vaccine interaction','',
       'Within each patient, compare Cy+GVAX with Cy alone at each intervention setting. Compare those effects with the original setting on relative and additive scales.',
       '', '| Setting | Day | Vaccine cancer effect % | Change in vaccine effect, pp | Additive interaction, % diagnosis cancer |','| --- | ---: | ---: | ---: | ---: |']
    for case in CASES:
        for day in (21,90):
            g=report['vaccine_effects'][case][str(day)]
            lines.append('| '+LABELS[case]+f' | {day} | '+' | '.join(f"{g[k]['median']:+.3f}" for k in ('vaccine_cancer_effect_pct','vaccine_cancer_effect_change_pp','vaccine_cancer_interaction_pct_baseline'))+' |')
    lines+=['','## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
       'Cancer, collagen, CXCL12 and M1/M2 population budgets are checked. M1-to-M2 and M2-to-M1 transfers cancel in total macrophage balance. Initial recruitment and transition flux multipliers are checked from identical full diagnosis states. Original snapshot/theta binding, XML hashes and reused trajectory hashes are checked.',
       '', 'Exported IFN-gamma is nM and is converted to pM for the native inverse-pM response coefficient. H_IL12 and phi_M2_skew are native exported gates. Cytokine source rates are reported in pmol/day, using 1000 pmol/nmol. The native signed recruitment crowding factor is preserved and its minimum recorded. Production code and binary remain unchanged.',
       '', 'Ranges in the JSON describe patients in one fitted posterior population. Reproduce: `make paper-macrophage`. Raw trajectories: `tmp/macrophage_experiment/`.', '']
    (OUT/'MACROPHAGE_REVIEW.md').write_text('\n'.join(lines))


def plot(effects,n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    colors={'collagen_half':'#777777','recruitment_half':'#558D55','recruitment_tenth':'#B45F06','M1_transition_2x':'#2166C1','M1_transition_4x':'#9B5555'}
    fig,axes=plt.subplots(2,3,figsize=(14,7.7),constrained_layout=True)
    keys=['macrophage_total_change_pct','m1_fraction_change_pp','collagen_mass_change_pct','macrophage_killing_change_pct','cd8_kill_rate_per_cancer_change_pct','cancer_cells_change_pct']
    titles=['A  Total macrophage abundance','B  M1 share of macrophages','C  Collagen mass','D  Macrophage cancer killing','E  CD8 killing per cancer cell','F  Viable cancer-cell burden']
    for case,color in colors.items():
        g=effects[(effects.case==case)&(effects.arm=='gvax')].groupby('day').median(numeric_only=True)
        for ax,key in zip(axes.flat,keys):ax.plot(g.index,g[key],marker='o',label=LABELS[case],color=color)
    for ax,key,title in zip(axes.flat,keys,titles):
        ax.axhline(0,color='#aaaaaa',lw=.8);ax.set(title=title,xlabel='Days after diagnosis',ylabel='Change vs original (percentage points)' if key.endswith('_pp') else 'Change vs original (%)')
    handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=5,fontsize=9)
    fig.suptitle(f'Macrophage interventions with Cy + GVAX: {n} frozen patients\nMedians of paired patient effects',fontsize=12)
    fig.savefig(OUT/'macrophage_experiment.png',dpi=180,bbox_inches='tight');plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid cohort size or workers')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'collagen_vaccine_endpoints.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads((OUT/'collagen_vaccine_summary.json').read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference endpoint hash failed')
    reference=pd.read_csv(refpath).set_index(['sample_index','case','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index')
    manifest=dict(protocol='macrophage-recruitment-repolarization-v1',population_id=selection['population_id'],sample_indices=ids,cases=CASES,
       inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(collagen.__file__),Path(barrier.__file__),Path(followup.__file__),Path(shared.__file__),shared.BINARY,shared.TEMPLATE,shared.DRUGS,shared.SELECTION,theta_path,refpath,shared.MODEL/'cpp/qsp/ode/ODE_system.cpp']},
       scenarios=followup.check_scenarios(),horizons_days=DAYS,arms=ARMS,new_branch_cadence_hours=1,refinement_cadence_hours=.25,
       design='Identical original-theta diagnosis states. Graded reduced macrophage recruitment or increased M2-to-M1 transition. Compare achieved abundance/composition, not equal intervention strength.')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,reference) for i in ids]
        for job in as_completed(jobs):
            r=job.result();records.append(r);print(f"{len(records)}/{len(ids)} patient {r['sample_index']}: {len(r['rows'])}/48 branches, {len(r['failures'])} failures",flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']])
    if frame.empty:raise SystemExit('No successful branches: see patient records')
    frame=frame.sort_values(['sample_index','case','day','arm']);frame.to_csv(OUT/'macrophage_endpoints.csv',index=False)
    summarize(frame,records,manifest,reference,len(ids))
    if any(not r['complete'] for r in records):raise SystemExit('Incomplete design: see patient failure records')


if __name__=='__main__':main()
