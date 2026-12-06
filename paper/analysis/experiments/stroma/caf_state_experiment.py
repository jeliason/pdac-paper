"""CAF state/abundance interventions versus collagen-only reduction.

Frozen diagnosis states, Cy alone/Cy+GVAX, exact days 21/42/60/90.
State shifts change only reversible iCAF-myCAF transition coefficients.
Abundance interventions increase death coefficients of all activated CAFs.
Parameter multipliers are not equivalent biological intervention strengths.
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
OUT=shared.ROOT/'paper/analysis';DATA=ROOT/'tmp/caf_state_experiment'
ARMS=collagen.ARMS;DAYS=followup.DAYS
DEATH_KEYS=('k_iCAF_death','k_myCAF_death','k_apCAF_death')
CASES={'original':{},'collagen_half':{collagen.PARAMETER:.5},
       'toward_myCAF':{'k_iCAF_to_myCAF':2.,'k_myCAF_to_iCAF':.5},
       'toward_iCAF':{'k_iCAF_to_myCAF':.5,'k_myCAF_to_iCAF':2.},
       'CAF_death_2x':{k:2. for k in DEATH_KEYS},'CAF_death_4x':{k:4. for k in DEATH_KEYS}}
REUSED={'original':'original','collagen_half':'production_50pct'}
LABELS={'original':'Original','collagen_half':'Collagen production 50%',
        'toward_myCAF':'Shift toward myCAF','toward_iCAF':'Shift toward iCAF',
        'CAF_death_2x':'CAF death rates 2×','CAF_death_4x':'CAF death rates 4×'}
MEASURES=barrier.MEASURES+('icaf','mycaf','apcaf','activated_caf','mycaf_fraction',
       'icaf_fraction','apcaf_fraction','caf_growth_support','vascular_growth_support',
       'il6_concentration','tgfb_concentration','treg','vascular_access','central_cd8',
       'transition_i_to_my','transition_my_to_i','caf_death','caf_activation',
       'caf_proliferation_net','caf_clearance','caf_capacity_fraction')


def intervention(params,case):
    if case not in CASES:raise ValueError('unknown CAF intervention')
    changed=dict(params)
    for key,factor in CASES[case].items():
        if not np.isfinite(params[key]) or params[key]<=0:raise ValueError('positive original parameter required')
        changed[key]*=factor
    if {k for k in params if params[k]!=changed[k]}!=set(CASES[case]):raise ValueError('unintended parameter change')
    return changed


def caf_fluxes(c,p):
    """Native cell/day CAF balances; cytokine outputs already concentrations.

    Logistic proliferation terms can be negative above their evolving niches.
    They are retained as signed net terms, rather than clipped to zero.
    """
    q,i,m,a=(c['V_T.'+k] for k in ('qPSC','iCAF','myCAF','apCAF'))
    tgf=c['V_T.TGFb'];tg= tgf/(p['TGFb_50_CAF_act']+tgf)
    inflammatory=c['H_IL1_eff']*(1+p['f_IL6_iCAF']*c['H_IL6_iCAF'])
    act_i=p['k_PSC_to_iCAF']*q*inflammatory
    act_m=p['k_PSC_to_myCAF']*q*tg
    act_a=p['k_PSC_to_apCAF']*q
    forward=p['k_iCAF_to_myCAF']*i*tg
    reverse=p['k_myCAF_to_iCAF']*m*inflammatory
    niche=p['f_stroma_max']*c['C_total']+p['K_stiff_niche']*c['H_stiff_fib']
    fa,fi=p['f_apCAF_of_total'],p['f_iCAF_of_non_apCAF']
    fractions={'icaf':(1-fa)*fi,'mycaf':(1-fa)*(1-fi),'apcaf':fa}
    counts={'icaf':i,'mycaf':m,'apcaf':a}
    activation={'icaf':act_i,'mycaf':act_m,'apcaf':act_a}
    transfers={'icaf':reverse-forward,'mycaf':forward-reverse,'apcaf':np.zeros_like(a)}
    clearance=p['k_cell_clear']*p['K_C2_recruit']/(c['C_total']**2+p['K_C2_recruit'])*(1-c['H_stiff_fib'])
    result={'transition_i_to_my':forward,'transition_my_to_i':reverse}
    for name,n in counts.items():
        native={'icaf':'iCAF','mycaf':'myCAF','apcaf':'apCAF'}[name]
        result[name+'_activation']=activation[name]
        result[name+'_proliferation_net']=p['k_'+native+'_prolif']*n*(1-n/(fractions[name]*niche+p['cell']))
        result[name+'_death']=p['k_'+native+'_death']*n
        result[name+'_clearance']=clearance*n
        result[name+'_net']=activation[name]+transfers[name]+result[name+'_proliferation_net']-result[name+'_death']-result[name+'_clearance']
    for term in ('activation','proliferation_net','death','clearance'):
        result['caf_'+term]=sum(result[name+'_'+term] for name in counts)
    return result


def derive(trajectory,names,params):
    values,native_error=barrier.derive(trajectory,names,params)
    c={name:trajectory[:,i] for i,name in enumerate(names)}
    p={**followup.DEFAULTS,**params}
    flux=caf_fluxes(c,p);values.update(flux)
    i,m,a=(c['V_T.'+key] for key in ('iCAF','myCAF','apCAF'));total=i+m+a
    support=p['k_stroma_support']*(p['k_stroma_iCAF']*i+p['k_stroma_myCAF']*m+p['k_stroma_apCAF']*a)
    noncollagen=p['C_cap0']+c['V_T.K_vasc']+support
    expected=noncollagen*values['collagen_growth_gate']
    capacity_error=float(np.max(abs(expected-values['cancer_capacity'])/np.maximum(abs(expected),1e-12)))
    if capacity_error>1e-10:raise ValueError('growth-capacity decomposition disagrees with native output')
    values.update(icaf=i,mycaf=m,apcaf=a,activated_caf=total,
        mycaf_fraction=m/total,icaf_fraction=i/total,apcaf_fraction=a/total,
        caf_growth_support=support,vascular_growth_support=c['V_T.K_vasc'],
        caf_capacity_fraction=support/noncollagen,il6_concentration=c['V_T.IL6'],
        tgfb_concentration=c['V_T.TGFb'],vascular_access=c['H_vasc'],central_cd8=c['V_C.CD8'])
    return values,native_error,capacity_error


def caf_budgets(t,values):
    result={}
    for name in ('icaf','mycaf','apcaf'):
        gross=sum(np.trapezoid(abs(values[name+'_'+k]),t) for k in ('activation','proliferation_net','death','clearance'))
        if name!='apcaf':gross+=np.trapezoid(values['transition_i_to_my']+values['transition_my_to_i'],t)
        residual=values[name][-1]-values[name][0]-np.trapezoid(values[name+'_net'],t)
        result[name+'_balance_relative_residual']=float(abs(residual)/max(abs(values[name][0]),abs(values[name][-1]),gross,1.))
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
                        values,native_error,capacity_error=derive(trajectory,names,changed)
                        if not all(np.isfinite(v).all() for v in values.values()):raise ValueError('nonfinite derived output')
                        budget=followup.integrate_budget(t,values['cancer_cells'],values)
                        checks={**caf_budgets(t,values),
                           'collagen_balance_relative_residual':barrier.balance_error(t,values,'collagen_mass','collagen_production','collagen_degradation'),
                           'cxcl12_balance_relative_residual':barrier.balance_error(t,values,'cxcl12_amount','cxcl12_production','cxcl12_degradation')}
                        if max(budget['cancer_balance_relative_residual'],*checks.values())<=followup.BUDGET_TOLERANCE:break
                        if reused or attempt==1:raise ValueError(f'mass balance failed: {checks}, {budget}')
                        cadence=.25
                    row=dict(sample_index=index,case=case,arm=arm,day=day,reused_reference=reused,
                       initial_species_identical=True,snapshot_sha256=snapshot_hash,original_xml_sha256=original_hash,
                       branch_xml_sha256=xml_hash,trajectory_sha256=shared.sha256(prefix.with_suffix('.bin')),
                       prefix=str(prefix),cadence_hours=cadence,native_death_flux_relative_error=native_error,
                       capacity_decomposition_relative_error=capacity_error,**budget,**checks)
                    for key,value in values.items():row[key]=float(value[-1]);row[key+'__baseline']=float(value[0])
                    for key in ('caf_activation','caf_proliferation_net','caf_death','caf_clearance','transition_i_to_my','transition_my_to_i'):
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
                for key in ('mycaf_fraction','icaf_fraction','apcaf_fraction','caf_capacity_fraction'):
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
    baseline_keys=('cancer_cells','tumor_volume_ml','icaf','mycaf','apcaf','collagen_mass','functional_cd8')
    scaling={'transition_i_to_my':'k_iCAF_to_myCAF','transition_my_to_i':'k_myCAF_to_iCAF',
             'icaf_death':'k_iCAF_death','mycaf_death':'k_myCAF_death','apcaf_death':'k_apCAF_death',
             'collagen_production':collagen.PARAMETER}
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
       **{'maximum_'+key:float(frame[key].max()) for key in frame if key.endswith('relative_residual') or key.endswith('relative_error')})


def summarize(frame,records,manifest,reference,n):
    effects,vaccine=compare(frame)
    effects.to_csv(OUT/'caf_state_effects.csv',index=False);vaccine.to_csv(OUT/'caf_state_vaccine_effects.csv',index=False)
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
       endpoints_sha256=shared.sha256(OUT/'caf_state_endpoints.csv'))
    (OUT/'caf_state_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    write_review(report,n);plot(effects,n)
    print(json.dumps({k:report[k] for k in ('n_complete_patients','n_successful_branches','n_new_branches','failures','validation')},indent=2))


def write_review(report,n):
    lines=['# CAF state and abundance experiment','',
       'Question: does changing or reducing CAFs improve cancer control differently from reducing collagen alone?',
       '',f"{n} patients, {report['n_successful_branches']} successful branches ({report['n_new_branches']} new, {report['n_reused_branches']} reused), {report['n_complete_patients']} complete patients.",
       'Arms: Cy alone and Cy+GVAX. Exact horizons: 21, 42, 60, 90 days. Original full diagnosis states and drug schedules are preserved.',
       '', '## Interventions','',
       '- Toward myCAF: double iCAF-to-myCAF and halve myCAF-to-iCAF transition coefficients.',
       '- Toward iCAF: halve iCAF-to-myCAF and double myCAF-to-iCAF coefficients.',
       '- CAF death 2× or 4×: multiply only death coefficients of iCAF, myCAF and apCAF. Quiescent PSC death, activation, proliferation and other parameters remain original.',
       '- Comparisons: unchanged model and 50% myCAF collagen production, reused from the validated collagen pilot.',
       '', 'Changing transition coefficients allows total CAF numbers and signaling to respond. Increasing death coefficients does not impose a fixed reduction in CAF abundance. These interventions are not matched doses or validated drugs.',
       '', '## Day-90 effects','',
       'All changes below compare the same patient and drug arm with its unchanged-model branch. Entries are medians of paired patient changes.',
       '', '| Intervention | Arm | Activated CAF % | myCAF fraction, pp | CAF growth support % | Collagen % | CXCL12 % | Cancer % | Total volume % | Patients with more cancer |',
       '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for case in CASES:
        if case=='original':continue
        for arm in ARMS:
            g=report['effects'][case][arm]['90']
            keys=['activated_caf_change_pct','mycaf_fraction_change_pp','caf_growth_support_change_pct','collagen_mass_change_pct','cxcl12_concentration_change_pct','cancer_cells_change_pct','tumor_volume_ml_change_pct']
            lines.append('| '+LABELS[case]+' | '+arm+' | '+' | '.join(f"{g[k]['median']:+.3f}" for k in keys)+f" | {g['n_cancer_increased']}/{n} |")
    g=report['effects']['toward_iCAF']['gvax']['90']
    m=report['effects']['toward_myCAF']['gvax']['90']
    col=report['effects']['collagen_half']['gvax']['90']
    lines+=['','## Biological interpretation','',
       f"The iCAF-directed shift reduces myCAF abundance by a median {g['mycaf_change_pct']['median']:+.1f}% and increases iCAF abundance by {g['icaf_change_pct']['median']:+.1f}%. Total activated CAF abundance changes by {g['activated_caf_change_pct']['median']:+.1f}%. This is a dynamic state intervention, not an exchange that fixes the total number of CAFs.",
       '', f"Under Cy+GVAX, its day-90 CAF growth-support contribution changes by {g['caf_growth_support_change_pct']['median']:+.1f}%, collagen by {g['collagen_mass_change_pct']['median']:+.1f}%, and CD8 killing per cancer cell by {g['cd8_kill_rate_per_cancer_change_pct']['median']:+.1f}%. CXCL12 concentration increases by {g['cxcl12_concentration_change_pct']['median']:+.1f}% and IL-6 by {g['il6_concentration_change_pct']['median']:+.1f}%. The median viable cancer change is {g['cancer_cells_change_pct']['median']:+.2f}%.",
       '', f"The myCAF-directed shift changes growth support by {m['caf_growth_support_change_pct']['median']:+.1f}%, collagen by {m['collagen_mass_change_pct']['median']:+.1f}% and CXCL12 concentration by {m['cxcl12_concentration_change_pct']['median']:+.1f}%. Its median viable cancer change is {m['cancer_cells_change_pct']['median']:+.2f}%. Lower CXCL12 alone does not predict the net cancer response.",
       '', f"The paired cancer change for the iCAF shift versus collagen-only reduction is a median {g['cancer_change_vs_collagen_pct']['median']:+.2f}%. Patients with more cancer than their unchanged-model branch number {g['n_cancer_increased']}/{n} for the iCAF shift and {col['n_cancer_increased']}/{n} for collagen-only reduction. CAF state and abundance changes affect growth support and immunity together. These co-varying outputs do not isolate the contribution of each pathway.",
       '', 'The CAF death-rate interventions give smaller median cancer reductions at the achieved abundance changes tested here. Their parameter multipliers are not matched to the strength of either the state-shift or collagen intervention.',
       '', '## Vaccine-added effect','',
       'Compare Cy+GVAX with Cy alone within each intervention. Changes in that vaccine effect are calculated within each patient before summarizing. Additive interactions are scaled by diagnosis cancer burden.',
       '', '| Setting | Day | Vaccine cancer effect % | Change in vaccine effect, pp | Additive interaction, % diagnosis cancer |','| --- | ---: | ---: | ---: | ---: |']
    for case in CASES:
        for day in (21,90):
            g=report['vaccine_effects'][case][str(day)]
            lines.append('| '+LABELS[case]+f' | {day} | '+' | '.join(f"{g[k]['median']:+.3f}" for k in ('vaccine_cancer_effect_pct','vaccine_cancer_effect_change_pp','vaccine_cancer_interaction_pct_baseline'))+' |')
    lines+=['','## Validation','', '```json',json.dumps(report['validation'],indent=2),'```','',
       'Cancer, collagen, CXCL12, and all three CAF population budgets are checked against trajectory changes. CAF transitions cancel in the combined population balance. Signed logistic proliferation terms are retained when populations exceed their evolving niches. Exported cytokines already have concentration units.',
       '', 'CAF and vascular contributions reconstruct native cancer growth capacity at every sampled state. The CAF contribution is a modeled growth-capacity term, not an independently measured biological capacity.',
       '', 'Original snapshot/theta bindings and hashes are checked. The full starting species vectors are identical across branches. Changed parameter XMLs have separate hashes and snapshots are never retagged. Production source and executable are unchanged.',
       '', 'All ranges describe patients in one frozen posterior population. Reproduce: `make paper-caf-state`. Raw trajectories: `tmp/caf_state_experiment/`.', '']
    (OUT/'CAF_STATE_REVIEW.md').write_text('\n'.join(lines))


def plot(effects,n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    colors={'collagen_half':'#777777','toward_myCAF':'#B45F06','toward_iCAF':'#2166C1','CAF_death_2x':'#558D55','CAF_death_4x':'#9B5555'}
    fig,axes=plt.subplots(2,3,figsize=(14,7.7),constrained_layout=True)
    keys=['activated_caf_change_pct','mycaf_fraction_change_pp','caf_growth_support_change_pct','collagen_mass_change_pct','cd8_kill_rate_per_cancer_change_pct','cancer_cells_change_pct']
    titles=['A  Activated CAF abundance','B  myCAF share of activated CAFs','C  CAF contribution to growth capacity','D  Collagen mass','E  CD8 killing per cancer cell','F  Viable cancer-cell burden']
    for case,color in colors.items():
        g=effects[(effects.case==case)&(effects.arm=='gvax')].groupby('day').median(numeric_only=True)
        for ax,key in zip(axes.flat,keys):ax.plot(g.index,g[key],marker='o',label=LABELS[case],color=color)
    for ax,key,title in zip(axes.flat,keys,titles):
        ax.axhline(0,color='#aaaaaa',lw=.8);ax.set(title=title,xlabel='Days after diagnosis',ylabel='Change vs original (percentage points)' if key.endswith('_pp') else 'Change vs original (%)')
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=5,fontsize=9)
    fig.suptitle(f'CAF interventions with Cy + GVAX: {n} frozen patients\nMedians of paired patient effects',fontsize=12)
    fig.savefig(OUT/'caf_state_experiment.png',dpi=180,bbox_inches='tight');plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text());ids=selection['sample_indices'][:args.n]
    if not 1<=args.n<=60 or args.workers<1:raise ValueError('invalid cohort size or workers')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv';refpath=OUT/'collagen_vaccine_endpoints.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released inputs changed')
    if json.loads((OUT/'collagen_vaccine_summary.json').read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('reference endpoint hash failed')
    reference=pd.read_csv(refpath).set_index(['sample_index','case','day','arm']);theta=pd.read_csv(theta_path).set_index('sample_index')
    manifest=dict(protocol='caf-state-and-abundance-v1',population_id=selection['population_id'],sample_indices=ids,cases=CASES,
       inputs={str(p):shared.sha256(p) for p in [Path(__file__),Path(collagen.__file__),Path(barrier.__file__),Path(followup.__file__),Path(shared.__file__),shared.BINARY,shared.TEMPLATE,shared.DRUGS,shared.SELECTION,theta_path,refpath,shared.MODEL/'cpp/qsp/ode/ODE_system.cpp']},
       scenarios=followup.check_scenarios(),horizons_days=DAYS,arms=ARMS,new_branch_cadence_hours=1,refinement_cadence_hours=.25,
       design='Identical original-theta diagnosis states. Reciprocal CAF transition shifts and graded activated-CAF death rates. Compare achieved abundance/composition, not equal intervention strength.')
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest();DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs=[pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,reference) for i in ids]
        for job in as_completed(jobs):
            r=job.result();records.append(r);print(f"{len(records)}/{len(ids)} patient {r['sample_index']}: {len(r['rows'])}/48 branches, {len(r['failures'])} failures",flush=True)
    frame=pd.DataFrame([r for record in records for r in record['rows']])
    if frame.empty:raise SystemExit('No successful branches: see patient records')
    frame=frame.sort_values(['sample_index','case','day','arm']);frame.to_csv(OUT/'caf_state_endpoints.csv',index=False)
    summarize(frame,records,manifest,reference,len(ids))
    if any(not r['complete'] for r in records):raise SystemExit('Incomplete design: see patient failure records')


if __name__=='__main__':main()
