"""Fixed-diagnosis graded collagen-production reduction crossed with vaccination.

Cy alone and Cy+GVAX are compared at exact days 21/42/60/90. Original
branches are reused from the validated question-1 follow-up. Reduced-production
branches change only k_col_myCAF_sec after diagnosis. No snapshot is retagged.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'tmp/cache'))
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.native import run_pex_counterfactuals as shared

OUT=shared.ROOT/'paper/analysis'
DATA=ROOT/'tmp/collagen_vaccine_interaction'
CASES={'original':1.,'production_75pct':.75,'production_50pct':.5}
ARMS=('cy_only','gvax')
DAYS=followup.DAYS
PARAMETER='k_col_myCAF_sec'
MEASURES=('collagen_mass','collagen_volume','collagen_fraction','cancer_cells','tumor_volume_ml',
          'noncollagen_volume','functional_cd8','total_cd8','cd8_treg','cd8_cancer_access',
          'cdc_access','cancer_capacity','cancer_proliferation','cd8_killing',
          'growth_rate_per_cancer','cd8_kill_rate_per_cancer','stiffness',
          'macrophage_killing','mature_cdc1','mature_cdc2','collagen_growth_gate',
          'functional_cd8_density','killing_per_functional_cd8')


def intervention(params,factor):
    if factor not in CASES.values() or params[PARAMETER]<=0 or not np.isfinite(params[PARAMETER]):
        raise ValueError('prespecified factor and positive original rate required')
    changed=dict(params)
    changed[PARAMETER]*=factor
    expected=set() if factor==1 else {PARAMETER}
    if {key for key in params if params[key]!=changed[key]}!=expected:
        raise ValueError('unexpected parameter change')
    return changed


def collagen_fluxes(collagen,mycaf,m2,volume,tgf_concentration,phi,f_nascent,params):
    """Native mg/day rates; exported TGF-beta is already a concentration."""
    production=params[PARAMETER]*(1-phi/params['phi_col_max'])*mycaf*(params['f_col_basal']+(1-params['f_col_basal'])*tgf_concentration/(params['TGFb_50_col_sec']+tgf_concentration))
    degradation=(params['k_col_deg']+params['k_MMP_M2']*m2/volume*f_nascent)*collagen
    return production,degradation


def derive(trajectory,names,params):
    values,native_error=followup.derive(trajectory,names,params,followup.DEFAULTS)
    c={n:trajectory[:,i] for i,n in enumerate(names)}
    p=lambda k:float(params.get(k,followup.DEFAULTS.get(k)))
    v=values['tumor_volume_ml']
    cp={key:p(key) for key in (PARAMETER,'phi_col_max','f_col_basal','TGFb_50_col_sec','k_col_deg','k_MMP_M2')}
    collagen_production,collagen_degradation=collagen_fluxes(c['V_T.collagen'],c['V_T.myCAF'],c['V_T.Mac_M2'],v,c['V_T.TGFb'],c['phi_collagen'],c['f_nascent'],cp)
    values.update(collagen_growth_gate=p('phi_col_50_Kmax')/(c['phi_collagen']+p('phi_col_50_Kmax')),
                  functional_cd8_density=values['functional_cd8']/v,
                  killing_per_functional_cd8=values['cd8_killing']/values['functional_cd8'],
                  collagen_fraction=c['phi_collagen'],collagen_volume=v*c['phi_collagen'],
                  noncollagen_volume=v*(1-c['phi_collagen']),stiffness=c['stiffness'],
                  cdc_access=1-c['H_pore_APC'],mature_cdc1=c['V_T.mcDC1'],mature_cdc2=c['V_T.mcDC2'],
                  growth_rate_per_cancer=values['cancer_proliferation']/values['cancer_cells'],
                  collagen_production=collagen_production,collagen_degradation=collagen_degradation)
    return values,native_error


def changed_branch(params,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence):
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash) or shared.sha256(snapshot)!=snapshot_hash:
        raise ValueError('original diagnosis snapshot provenance mismatch')
    # Omit CLI params-hash for an intentionally changed XML. Verify the original
    # header and snapshot SHA explicitly; record the branch XML separately.
    cmd=[str(shared.BINARY),'--param',str(xml),'--initial-state',str(snapshot),
         '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
         '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
         '--t-end-days',str(day),'--min-cadence-hours',str(cadence),
         '--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
    process=subprocess.run(cmd,capture_output=True,text=True,timeout=300)
    prefix.with_suffix('.log').write_text(process.stdout+process.stderr)
    if process.returncode:raise RuntimeError(f'exit {process.returncode}: {process.stderr[-900:]}')
    return followup.read_branch(prefix)


def run_patient(index,params,manifest_hash,reference):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True)
    record_path=folder/'record.json'
    if record_path.exists():
        record=json.loads(record_path.read_text())
        if record.get('manifest_hash')==manifest_hash and record.get('complete'):
            for row in record['rows']:
                if shared.sha256(Path(row['prefix']).with_suffix('.bin'))!=row['trajectory_sha256']:
                    raise ValueError('cached trajectory hash mismatch')
            return record
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    original_hash=hashlib.sha256(renderer.render(params)).hexdigest()
    snapshot=folder/'diagnosis.qsth'
    source=followup.DATA/str(index)/'diagnosis.qsth'
    if shared.QsthHeader.parse(source).params_hash!=shared.wire_hash(original_hash):
        raise ValueError('follow-up diagnosis snapshot does not match original parameters')
    shutil.copyfile(source,snapshot)
    snapshot_hash=shared.sha256(snapshot)
    baseline_species=None
    rows=[];failures=[]
    for case,factor in CASES.items():
        altered=intervention(params,factor)
        xml=folder/f'{case}.xml';xml.write_bytes(renderer.render(altered))
        xml_hash=shared.sha256(xml)
        if factor==1 and xml_hash!=original_hash:raise ValueError('original XML mismatch')
        for day in DAYS:
            for arm in ARMS:
                prefix=Path(reference.loc[(index,day,arm),'prefix']) if case=='original' else folder/f'{case}__{arm}_day{day}'
                try:
                    cadence=6
                    if case=='original':
                        if shared.sha256(prefix.with_suffix('.bin'))!=reference.loc[(index,day,arm),'trajectory_sha256']:
                            raise ValueError('reference trajectory changed')
                        trajectory,header,names,n_species=followup.read_branch(prefix)
                        cadence=int(reference.loc[(index,day,arm),'cadence_hours'])
                    else:
                        trajectory,header,names,n_species=changed_branch(altered,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence)
                    t=header.time_days
                    if abs(t[0])>1e-9 or abs(t[-1]-day)>1e-7:raise ValueError('wrong exact horizon')
                    if baseline_species is None:baseline_species=trajectory[0,:n_species].copy()
                    if not np.array_equal(baseline_species,trajectory[0,:n_species]):raise ValueError('diagnosis species changed')
                    values,native_error=derive(trajectory,names,altered)
                    budget=followup.integrate_budget(t,values['cancer_cells'],values)
                    collagen_change=values['collagen_mass'][-1]-values['collagen_mass'][0]
                    collagen_net=np.trapezoid(values['collagen_production']-values['collagen_degradation'],t)
                    collagen_error=abs(collagen_change-collagen_net)/max(values['collagen_mass'][0],values['collagen_mass'][-1],abs(collagen_net),1e-10)
                    if case!='original' and (budget['cancer_balance_relative_residual']>followup.BUDGET_TOLERANCE or collagen_error>followup.BUDGET_TOLERANCE):
                        cadence=1
                        trajectory,header,names,n_species=changed_branch(altered,xml,snapshot,original_hash,snapshot_hash,prefix,arm,day,cadence)
                        t=header.time_days
                        if not np.array_equal(baseline_species,trajectory[0,:n_species]):raise ValueError('baseline changed on refinement')
                        values,native_error=derive(trajectory,names,altered)
                        budget=followup.integrate_budget(t,values['cancer_cells'],values)
                        collagen_change=values['collagen_mass'][-1]-values['collagen_mass'][0]
                        collagen_net=np.trapezoid(values['collagen_production']-values['collagen_degradation'],t)
                        collagen_error=abs(collagen_change-collagen_net)/max(values['collagen_mass'][0],values['collagen_mass'][-1],abs(collagen_net),1e-10)
                    if budget['cancer_balance_relative_residual']>followup.BUDGET_TOLERANCE or collagen_error>followup.BUDGET_TOLERANCE:
                        raise ValueError(f'mass-balance residual: cancer {budget}, collagen {collagen_error}')
                    row={'sample_index':index,'case':case,'factor':factor,'arm':arm,'day':day,
                         PARAMETER:altered[PARAMETER],'initial_species_identical':True,'reused_reference':case=='original',
                         'original_xml_sha256':original_hash,'branch_xml_sha256':xml_hash,
                         'snapshot_sha256':snapshot_hash,'trajectory_sha256':shared.sha256(prefix.with_suffix('.bin')),
                         'prefix':str(prefix),'cadence_hours':cadence,'native_death_flux_relative_error':native_error,
                         'collagen_balance_relative_residual':float(collagen_error),**budget}
                    for key,value in values.items():
                        row[f'{key}__baseline']=float(value[0]);row[key]=float(value[-1])
                    rows.append(row)
                except Exception as exc:
                    failures.append({'sample_index':index,'case':case,'arm':arm,'day':day,'error':str(exc)})
    record={'sample_index':index,'manifest_hash':manifest_hash,'complete':len(rows)==len(CASES)*len(ARMS)*len(DAYS),
            'rows':rows,'failures':failures}
    record_path.write_text(json.dumps(record,indent=2)+'\n')
    return record


def paired_effects(frame):
    if frame.duplicated(['sample_index','case','day','arm']).any():raise ValueError('duplicate branches')
    effects=[];interactions=[]
    for (index,day),g in frame.groupby(['sample_index','day']):
        p=g.set_index(['case','arm'])
        baseline=p.iloc[0].cancer_cells__baseline
        if not (p.cancer_cells__baseline==baseline).all():raise ValueError('paired baselines differ')
        if set(p.index)!=set((case,arm) for case in CASES for arm in ARMS):continue
        for case,factor in CASES.items():
            for arm in ARMS:
                a,b=p.loc[(case,arm)],p.loc[('original',arm)]
                row={'sample_index':index,'day':day,'case':case,'factor':factor,'arm':arm,'baseline_cancer_cells':baseline}
                for key in MEASURES:
                    if b[key]<=0:raise ValueError(f'positive reference required: {key}')
                    row[f'{key}_change_pct']=100*(a[key]/b[key]-1)
                    row[f'{key}_difference']=a[key]-b[key]
                for key in followup.FLUXES:
                    row[f'cumulative_{key}_difference']=a[f'cumulative_{key}']-b[f'cumulative_{key}']
                row['cancer_difference_from_budget']=row['cumulative_cancer_proliferation_difference']-sum(row[f'cumulative_{key}_difference'] for key in followup.FLUXES[1:])
                effects.append(row)
            vaccine,control=p.loc[(case,'gvax')],p.loc[(case,'cy_only')]
            ref_vaccine,ref_control=p.loc[('original','gvax')],p.loc[('original','cy_only')]
            row={'sample_index':index,'day':day,'case':case,'factor':factor,'baseline_cancer_cells':baseline}
            for key in ('cancer_cells','tumor_volume_ml','functional_cd8','cd8_treg'):
                if control[key]<=0 or ref_control[key]<=0:raise ValueError('positive vaccine comparator required')
                row[f'vaccine_{key}_effect_pct']=100*(vaccine[key]/control[key]-1)
                row[f'vaccine_{key}_effect_change_pp']=100*(vaccine[key]/control[key]-ref_vaccine[key]/ref_control[key])
                row[f'vaccine_{key}_difference']=vaccine[key]-control[key]
                row[f'vaccine_{key}_difference_interaction']=vaccine[key]-control[key]-(ref_vaccine[key]-ref_control[key])
            row['vaccine_cancer_interaction_pct_baseline']=100*row['vaccine_cancer_cells_difference_interaction']/baseline
            interactions.append(row)
    return pd.DataFrame(effects),pd.DataFrame(interactions)


def validate(frame,reference):
    if not frame.initial_species_identical.all():raise ValueError('starting state mismatch')
    if not frame.groupby('sample_index').snapshot_sha256.nunique().eq(1).all():raise ValueError('multiple diagnosis snapshots')
    original=frame[frame.case=='original'].set_index(['sample_index','day','arm'])
    errors=[];initial_errors=[]
    for key,row in original.iterrows():
        for endpoint in ('cancer_cells','tumor_volume_ml','functional_cd8','cd8_treg','collagen_mass'):
            expected=reference.loc[key,endpoint]
            errors.append(abs(row[endpoint]-expected)/max(abs(expected),1e-12))
    for (index,day,arm),g in frame.groupby(['sample_index','day','arm']):
        original=g[g.case=='original'].iloc[0]
        for _,row in g.iterrows():
            if not np.isclose(row[PARAMETER],original[PARAMETER]*row.factor,rtol=1e-12):raise ValueError('incorrect parameter factor')
            expected=original.collagen_production__baseline*row.factor
            initial_errors.append(abs(row.collagen_production__baseline-expected)/max(abs(expected),1e-12))
            for endpoint in ('cancer_cells','collagen_mass','functional_cd8','tumor_volume_ml'):
                if row[f'{endpoint}__baseline']!=original[f'{endpoint}__baseline']:raise ValueError('baseline quantity changed')
    if max(errors)>1e-10 or max(initial_errors)>1e-10:raise ValueError('reference or intervention control failed')
    return {'identical_starting_species':True,'reference_endpoint_checks':len(errors),
            'maximum_reference_relative_error':max(errors),'maximum_initial_collagen_production_scaling_error':max(initial_errors),
            'maximum_native_death_flux_relative_error':float(frame.native_death_flux_relative_error.max()),
            'maximum_cancer_balance_relative_residual':float(frame.cancer_balance_relative_residual.max()),
            'maximum_collagen_balance_relative_residual':float(frame.collagen_balance_relative_residual.max())}


def summarize(frame,records,manifest,reference,n):
    effects,interactions=paired_effects(frame)
    effects.to_csv(OUT/'collagen_vaccine_intervention_effects.csv',index=False)
    interactions.to_csv(OUT/'collagen_vaccine_interactions.csv',index=False)
    results={};vaccine={}
    for (case,arm,day),g in effects.groupby(['case','arm','day']):
        metrics=[c for c in g.select_dtypes(include='number') if c not in ('sample_index','factor','day','baseline_cancer_cells')]
        results.setdefault(case,{}).setdefault(arm,{})[str(day)]={'n_patients':len(g),**{k:followup.quantiles(g[k]) for k in metrics},
            'fraction_cancer_increased':float((g.cancer_cells_change_pct>0).mean()),
            'fraction_volume_down_cancer_up':float(((g.tumor_volume_ml_change_pct<0)&(g.cancer_cells_change_pct>0)).mean())}
    for (case,day),g in interactions.groupby(['case','day']):
        metrics=[c for c in g.select_dtypes(include='number') if c not in ('sample_index','factor','day','baseline_cancer_cells')]
        vaccine.setdefault(case,{})[str(day)]={'n_patients':len(g),**{k:followup.quantiles(g[k]) for k in metrics}}
    report={'manifest':manifest,'n_requested':n,'n_complete_patients':sum(r['complete'] for r in records),
            'n_successful_branches':len(frame),'n_reused_reference_branches':int(frame.reused_reference.sum()),
            'n_new_branches':int((~frame.reused_reference).sum()),'failures':[x for r in records for x in r['failures']],
            'validation':validate(frame,reference),'intervention_effects':results,'vaccine_interactions':vaccine,
            'scope':'60 previously frozen patients from one posterior population; ranges describe patients, not posterior uncertainty',
            'endpoints_sha256':shared.sha256(OUT/'collagen_vaccine_endpoints.csv')}
    (OUT/'collagen_vaccine_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    plot(effects,interactions,n)
    plot_volume_discordance(effects,n)
    lines=['# Collagen production × vaccine experiment','',
           'Question: can reducing collagen improve immunity while releasing a constraint on cancer growth?',
           '',f"Patients: {n}; complete patients: {report['n_complete_patients']}; branches: {len(frame)} ({report['n_new_branches']} new, {report['n_reused_reference_branches']} reused).",
           'Only k_col_myCAF_sec changes after the original diagnosis state: original, 75%, or 50% production rate.',
           'Arms: Cy alone and Cy+GVAX. Exact days: 21, 42, 60, 90. Drug schedules are unchanged.',
           'All effects compare the same patient and arm with its unchanged-production reference. All ranges are patient ranges in one population.',
           '', '| Production rate | Arm | Day | Collagen mass change (%) | Cancer capacity change (%) | Functional CD8 change (%) | Cancer proliferation change (%) | CD8 killing change (%) | Viable cancer change (%) | Total volume change (%) |',
           '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |']
    for case in ('production_75pct','production_50pct'):
        for arm in ARMS:
            for day,g in results[case][arm].items():
                vals=[g[f'{key}_change_pct']['median'] for key in ('collagen_mass','cancer_capacity','functional_cd8','cancer_proliferation','cd8_killing','cancer_cells','tumor_volume_ml')]
                lines.append(f'| {CASES[case]} | {arm} | {day} | '+' | '.join(f'{v:+.3f}' for v in vals)+' |')
    lines+=['','## Vaccine interaction','',
            'The vaccine-added effect compares Cy+GVAX with Cy alone at each production setting. The difference-in-differences compares those paired absolute vaccine effects with the original production setting, scaled by the original diagnosis cancer count. Negative cancer interactions indicate a larger vaccine-added reduction on that additive scale.',
            'A second metric compares vaccine relative effects in percentage points. Report both scales: changing the control cancer burden can change the interaction interpretation.',
            '', '| Production rate | Day | Vaccine cancer effect (%) | Change in vaccine effect (percentage points) | Cancer interaction (% of baseline cancer) |',
            '| --- | --- | --- | --- | --- |']
    for case,days in vaccine.items():
        for day,g in days.items():
            lines.append(f"| {CASES[case]} | {day} | {g['vaccine_cancer_cells_effect_pct']['median']:+.3f} | {g['vaccine_cancer_cells_effect_change_pp']['median']:+.3f} | {g['vaccine_cancer_interaction_pct_baseline']['median']:+.3f} |")
    lines+=['','## Main findings and patient variation','',
            'The figures and summaries below describe the current 60-patient subset. Mechanistic route-isolation and confirmation across posterior populations remain next steps.']
    for arm in ARMS:
        g=results['production_50pct'][arm]['90']
        patient_effects=effects[(effects.case=='production_50pct')&(effects.arm==arm)&(effects.day==90)]
        q=g['cancer_cells_change_pct']
        lines += [f"- At 50% production, {arm}, day 90: median collagen change {g['collagen_mass_change_pct']['median']:+.1f}%, cancer change {q['median']:+.2f}% (central 80% {q['q10']:+.2f} to {q['q90']:+.2f}%), and total volume change {g['tumor_volume_ml_change_pct']['median']:+.2f}%.",
                  f"  {int((patient_effects.cancer_cells_change_pct>0).sum())}/{len(patient_effects)} patients had more viable cancer cells despite reduced total volume.",
                  f"  The collagen-dependent growth-capacity multiplier increased by a median {g['collagen_growth_gate_change_pct']['median']:.2f}%, cancer-cell access by {g['cd8_cancer_access_change_pct']['median']:.1f}%, and CD8 killing per viable cancer cell by {g['cd8_kill_rate_per_cancer_change_pct']['median']:.1f}%."]
        for increased,subgroup in patient_effects.groupby(patient_effects.cancer_cells_change_pct>0):
            growth=100*subgroup.cumulative_cancer_proliferation_difference/subgroup.baseline_cancer_cells
            killing=100*subgroup.cumulative_cd8_killing_difference/subgroup.baseline_cancer_cells
            lines.append(f"  In the {len(subgroup)} patients with {'increased' if increased else 'decreased'} cancer burden, median additional cumulative proliferation was {np.median(growth):+.2f}% of diagnosis cancer burden and additional cumulative CD8 killing was {np.median(killing):+.2f}%. These groups are defined after the experiment and are descriptive, not a baseline selection rule.")
    g=vaccine['production_50pct']['90']
    lines += [f"- The median within-patient change in the vaccine-relative cancer effect was {g['vaccine_cancer_cells_effect_change_pp']['median']:+.2f} percentage points at day 90. The median additive interaction was {g['vaccine_cancer_interaction_pct_baseline']['median']:+.2f}% of diagnosis cancer burden.",
              '- The intervention improves modeled access and killing while relaxing a collagen-dependent limit on cancer growth. The net result varies among patients. Changes in cancer abundance, growth, and cell density can also feed back on the rates; their separate causal contributions have not been isolated by this factorial experiment.',
              '- Smaller physical tumors can coexist with more viable cancer cells. Track matrix volume separately from cancer-cell burden when interpreting the intervention.', '']
    lines+=['','## Validation','','```json',json.dumps(report['validation'],indent=2),'```','',
            'The experiment changes one parameter from identical original-theta snapshots. Headers are verified against the original XML and never retagged; changed XML hashes are recorded separately.',
            'Cancer budgets reconstruct native proliferation, baseline death, CD8 killing, and macrophage killing. Collagen production and degradation budgets are independently checked against collagen change.',
            'Total volume includes collagen. Reduced physical volume is not evidence of fewer viable cancer cells. No route-isolation experiment is included here.',
            '', 'Reproduce: make paper-collagen-vaccine','']
    (OUT/'COLLAGEN_VACCINE_REVIEW.md').write_text('\n'.join(lines))
    print(json.dumps({'n_successful_branches':len(frame),'validation':report['validation']},indent=2),flush=True)


def plot(effects,interactions,n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,2,figsize=(11,7.5),constrained_layout=True)
    colors={'production_75pct':'#B45F06','production_50pct':'#2166C1'}
    for case,color in colors.items():
        for arm,style in [('cy_only','--'),('gvax','-')]:
            g=effects[(effects.case==case)&(effects.arm==arm)].groupby('day').median(numeric_only=True)
            label=f'{int((1-CASES[case])*100)}% lower production, '+('Cy' if arm=='cy_only' else 'Cy + GVAX')
            axes[0,0].plot(g.index,g.collagen_mass_change_pct,color=color,ls=style,marker='o',label=label)
            axes[0,1].plot(g.index,g.cancer_cells_change_pct,color=color,ls=style,marker='o')
    g=effects[(effects.case=='production_50pct')&(effects.arm=='gvax')].groupby('day').median(numeric_only=True)
    for key,label,color in [('cancer_capacity','Cancer capacity','#777777'),('growth_rate_per_cancer','Proliferation per cancer cell','#B45F06'),('cd8_kill_rate_per_cancer','CD8 killing per cancer cell','#2166C1')]:
        axes[1,0].plot(g.index,g[f'{key}_change_pct'],marker='o',label=label,color=color)
    for case,color in [('original','#444444'),*colors.items()]:
        q=interactions[interactions.case==case].groupby('day').vaccine_cancer_cells_effect_pct.quantile([.1,.5,.9]).unstack()
        axes[1,1].plot(q.index,q[.5],color=color,marker='o',label=f'{int(CASES[case]*100)}% production')
        if case=='production_50pct':axes[1,1].fill_between(q.index,q[.1],q[.9],color=color,alpha=.12)
    for ax,title in zip(axes.flat,['A  Achieved collagen change','B  Viable cancer-cell change','C  Competing processes: 50% production, Cy + GVAX','D  Vaccine-added cancer effect']):
        ax.axhline(0,color='#999999',lw=.8);ax.set(title=title,xlabel='Days after diagnosis')
    axes[0,0].set_ylabel('Collagen mass change vs original (%)')
    axes[0,1].set_ylabel('Viable cancer change vs original (%)')
    axes[1,0].set_ylabel('Paired change vs original (%)')
    axes[1,1].set_ylabel('Cy + GVAX vs Cy alone (%)')
    axes[0,0].legend(fontsize=8);axes[1,0].legend(fontsize=8);axes[1,1].legend(fontsize=8)
    fig.suptitle(f'Collagen production reduction × vaccination: {n} frozen patients\nLines: patient medians; shading in D: central 80% at 50% production',fontsize=12)
    fig.savefig(OUT/'collagen_vaccine.png',dpi=180);plt.close(fig)


def plot_volume_discordance(effects,n):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10,4.5),sharex=True,sharey=True,constrained_layout=True)
    for ax,arm,title in zip(axes,ARMS,['A  Cy alone','B  Cy + GVAX']):
        g=effects[(effects.case=='production_50pct')&(effects.arm==arm)&(effects.day==90)]
        increased=g.cancer_cells_change_pct>0
        for mask,label,color in [(~increased,'Fewer cancer cells','#2166C1'),(increased,'More cancer cells','#B45F06')]:
            ax.scatter(g.loc[mask,'tumor_volume_ml_change_pct'],g.loc[mask,'cancer_cells_change_pct'],s=25,alpha=.8,label=label,color=color)
        ax.axhline(0,color='#777777',lw=.8);ax.axvline(0,color='#777777',lw=.8)
        ax.set(title=title,xlabel='Total tumor volume change vs original (%)')
        ax.text(.04,.05,f'{int(increased.sum())}/{len(g)} have more cancer cells',transform=ax.transAxes,fontsize=10)
    axes[0].set_ylabel('Viable cancer-cell change vs original (%)');axes[0].legend(fontsize=9)
    fig.suptitle(f'50% collagen production, day 90: {n} matched patients',fontsize=12)
    fig.savefig(OUT/'collagen_vaccine_volume_vs_cancer.png',dpi=180);plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args();selection=json.loads(shared.SELECTION.read_text())
    if not 1<=args.n<=len(selection['sample_indices']) or args.workers<1:raise ValueError('invalid cohort or workers')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released binary or pool changed')
    refpath=OUT/'treatment_followup_endpoints.csv';refsummary=OUT/'treatment_followup_summary.json'
    reference=pd.read_csv(refpath)
    if json.loads(refsummary.read_text())['endpoints_sha256']!=shared.sha256(refpath):raise ValueError('follow-up reference hash mismatch')
    ids=selection['sample_indices'][:args.n]
    reference=reference[reference.sample_index.isin(ids)&reference.arm.isin(ARMS)].set_index(['sample_index','day','arm'])
    if len(reference)!=len(ids)*len(ARMS)*len(DAYS):raise ValueError('incomplete reference design')
    theta=pd.read_csv(theta_path).set_index('sample_index').loc[ids]
    manifest={'protocol':'post-diagnosis-collagen-production-vaccine-v1','population_id':selection['population_id'],
              'script_sha256':shared.sha256(Path(__file__)),'followup_script_sha256':shared.sha256(Path(followup.__file__)),
              'shared_runner_sha256':shared.sha256(Path(shared.__file__)),'binary_sha256':shared.sha256(shared.BINARY),
              'template_sha256':shared.sha256(shared.TEMPLATE),'selection_sha256':shared.sha256(shared.SELECTION),
              'theta_sha256':shared.sha256(theta_path),'drug_metadata_sha256':shared.sha256(shared.DRUGS),
              'reference_endpoints_sha256':shared.sha256(refpath),'reference_summary_sha256':shared.sha256(refsummary),
              'model_rhs_sha256':shared.sha256(shared.MODEL/'cpp/qsp/ode/ODE_system.cpp'),
              'scenarios':followup.check_scenarios(),'cases':CASES,'parameter':PARAMETER,'horizons_days':DAYS,'arms':ARMS,'sample_indices':ids,
              'snapshot_policy':'original-theta snapshot verified by header and SHA; identical states; never retagged',
              'interaction_scales':['paired cancer difference-in-differences divided by diagnosis cancer count','change in vaccine relative effect, percentage points']}
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True,exist_ok=True);(DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,reference):i for i in ids}
        for job in as_completed(jobs):
            r=job.result();records.append(r)
            print(f"{len(records)}/{len(ids)} patient {r['sample_index']}: {len(r['rows'])}/24 branches, {len(r['failures'])} failures",flush=True)
    frame=pd.DataFrame([row for r in records for row in r['rows']]).sort_values(['sample_index','case','day','arm'])
    frame.to_csv(OUT/'collagen_vaccine_endpoints.csv',index=False)
    summarize(frame,records,manifest,reference,len(ids))
    if any(not r['complete'] for r in records):raise SystemExit('incomplete experiment; see explicit failures')


if __name__=='__main__':main()
