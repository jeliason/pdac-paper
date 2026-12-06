"""Matched single-course treatment follow-up and native cancer growth/death budgets.

Restart all regimens from each frozen patient's unchanged diagnosis state.
Exact endpoint runs avoid treating the nearest saved row as day 21/42/60/90.
No surgery, redosing, model intervention, or recalibration is introduced.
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
import yaml

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / 'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME', str(ROOT / 'tmp/cache'))
from paper.analysis.native import run_pex_counterfactuals as shared

OUT = shared.ROOT / 'paper/analysis'
DATA = ROOT / 'tmp/treatment_followup'
DAYS = (21, 42, 60, 90)
BASE_SCENARIOS = {**shared.SCENARIOS,
                  'nivo': OUT / 'scenarios/gvax_nivo_exact_day21.yaml'}
ARMS = tuple(BASE_SCENARIOS)
SCENARIOS = {a: {day: OUT / f'scenarios/treatment_followup/{a}_day{day}.yaml' for day in DAYS} for a in ARMS}
FLUXES = ('cancer_proliferation', 'natural_death', 'cd8_killing', 'macrophage_killing')
COMPARISONS = {'gvax_vs_untreated': ('gvax', 'untreated'),
               'gvax_vs_cy_only': ('gvax', 'cy_only'),
               'nivo_vs_gvax': ('nivo', 'gvax')}
DEFAULTS = shared.CppRunner(shared.BINARY, shared.TEMPLATE, healthy_state_yaml=shared.HEALTHY).template_defaults
BUDGET_TOLERANCE = .005  # 0.5% of the larger of initial burden and gross turnover.


def quantiles(values):
    values = np.asarray(values, float)
    if len(values) == 0 or not np.isfinite(values).all():
        raise ValueError('finite, nonempty summary required')
    return dict(zip(('q10', 'median', 'q90'), np.quantile(values, [.1, .5, .9]).tolist()))


def integrate_budget(time, cancer, fluxes):
    """Integrate native cell/day fluxes; check live-cancer mass balance."""
    time, cancer = np.asarray(time, float), np.asarray(cancer, float)
    if time.ndim != 1 or len(time) < 2 or np.any(np.diff(time) <= 0):
        raise ValueError('strictly increasing time required')
    if cancer.shape != time.shape or not np.isfinite(cancer).all():
        raise ValueError('finite cancer trajectory required')
    totals = {}
    for name in FLUXES:
        rate = np.asarray(fluxes[name], float)
        if rate.shape != time.shape or not np.isfinite(rate).all() or np.min(rate) < -1e-8:
            raise ValueError('finite nonnegative fluxes required')
        totals[name] = float(np.trapezoid(rate, time))
    expected = totals['cancer_proliferation'] - sum(totals[k] for k in FLUXES[1:])
    error = (cancer[-1] - cancer[0]) - expected
    scale = max(float(cancer[0]), float(cancer[-1]), sum(totals.values()), 1.)
    return {**{f'cumulative_{k}': v for k, v in totals.items()},
            'cancer_balance_residual_cells': float(error),
            'cancer_balance_relative_residual': float(abs(error) / scale)}


def derive(trajectory, names, params, defaults):
    c = {n: trajectory[:, i] for i, n in enumerate(names)}
    par = lambda k: float(params.get(k, defaults.get(k)))
    v = shared.derived_trajectories(trajectory, names, params, defaults)
    cancer, m1 = c['V_T.C1'], c['V_T.Mac_M1']
    if not np.allclose(cancer, c['C_total'], rtol=1e-12, atol=1e-6):
        raise ValueError('live cancer and exported C_total disagree')
    if np.max(np.abs(c['k_C1_therapy'])) > 1e-12:
        raise ValueError('unexpected direct cancer-therapy death term')
    fluxes = {
        'cancer_proliferation': par('k_C1_growth') * cancer * np.log(np.maximum(c['C_max'] / (cancer + par('cell')), 1.)),
        'natural_death': par('k_C1_death') * cancer,
        'cd8_killing': c['k_C_Tcell_eff'] * cancer,
        'macrophage_killing': par('k_M1_phago') * cancer * m1 / (m1 + par('K_M1_phago') * cancer + par('cell')) * (1-c['H_Mac_C']) * (1-c['H_IL10_phago']),
    }
    # Exported R_Tcell is total cancer death, not CD8 killing alone.
    death = sum(fluxes[k] for k in FLUXES[1:])
    denominator = np.maximum(np.abs(c['R_Tcell']), 1e-12)
    native_error = float(np.max(np.abs(death-c['R_Tcell']) / denominator))
    if native_error > 1e-9:
        raise ValueError(f'reconstructed death flux disagrees with native rule: {native_error}')
    v.update(fluxes)
    v.update(cancer_cells=cancer, nonviable_cancer=c['V_T.C_x'],
             collagen_mass=c['V_T.collagen'], macrophage_m1=m1,
             macrophage_m2=c['V_T.Mac_M2'], cancer_capacity=c['C_max'],
             cd8_kill_rate_per_cancer=c['k_C_Tcell_eff'],
             cd8_cancer_access=1-c['H_pore_T'], cd8_entry_access=1-c['H_CXCL12_Texcl'],
             pd1_killing_access=1-c['H_PD1_C1'], myeloid_killing_access=1-c['H_MDSC'])
    return v, native_error


def check_scenarios():
    audit = {}
    for arm in ARMS:
        source = yaml.safe_load(BASE_SCENARIOS[arm].read_text())
        audit[arm] = {}
        for day in DAYS:
            path = SCENARIOS[arm][day]
            followup = yaml.safe_load(path.read_text())
            expected = json.loads(json.dumps(source))
            expected['sim_config']['stop_time'] = day
            for config in (expected, followup):
                config.pop('notes', None)
                config.pop('scenario_context', None)
            if expected != followup:
                raise ValueError(f'{arm}/{day}: follow-up changes more than stop time')
            audit[arm][str(day)] = {'source': str(BASE_SCENARIOS[arm]), 'source_sha256': shared.sha256(BASE_SCENARIOS[arm]),
                                   'followup': str(path), 'followup_sha256': shared.sha256(path), 'dosing_unchanged': True}
    return audit


def read_branch(prefix):
    trajectory, header = shared.read_binary_trajectory(prefix.with_suffix('.bin'))
    species = prefix.with_suffix('.species.txt').read_text().splitlines()
    names = species + prefix.with_suffix('.comps.txt').read_text().splitlines() + prefix.with_suffix('.rules.txt').read_text().splitlines()
    if trajectory.shape[1] != len(names) or not np.isfinite(trajectory).all():
        raise ValueError('incomplete or nonfinite trajectory')
    return trajectory, header, names, len(species)


def run_branch(params, xml, snapshot, xml_hash, snapshot_hash, prefix, arm, day, cadence):
    if shared.QsthHeader.parse(snapshot).params_hash != shared.wire_hash(xml_hash) or shared.sha256(snapshot) != snapshot_hash:
        raise ValueError('diagnosis snapshot provenance mismatch')
    command = [str(shared.BINARY), '--param', str(xml), '--initial-state', str(snapshot),
               '--params-hash', shared.wire_hash(xml_hash),
               '--binary-out', str(prefix.with_suffix('.bin')),
               '--species-out', str(prefix.with_suffix('.species.txt')),
               '--compartments-out', str(prefix.with_suffix('.comps.txt')),
               '--rules-out', str(prefix.with_suffix('.rules.txt')),
               '--t-end-days', str(day), '--min-cadence-hours', str(cadence),
               '--scenario', str(SCENARIOS[arm][day]), '--drug-metadata', str(shared.DRUGS)]
    process = subprocess.run(command, capture_output=True, text=True, timeout=300)
    prefix.with_suffix('.log').write_text(process.stdout + process.stderr)
    if process.returncode:
        raise RuntimeError(f'exit {process.returncode}: {process.stderr[-800:]}')
    return read_branch(prefix)


def run_patient(index, params, manifest_hash):
    folder = DATA / str(index)
    folder.mkdir(parents=True, exist_ok=True)
    record_path = folder / 'record.json'
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record.get('manifest_hash') == manifest_hash and record.get('complete'):
            for row in record['rows']:
                prefix = Path(row['prefix'])
                if shared.sha256(prefix.with_suffix('.bin')) != row['trajectory_sha256']:
                    raise ValueError('cached trajectory hash mismatch')
            return record
    renderer = shared.ParamXMLRenderer(shared.TEMPLATE)
    xml = folder / 'original.xml'
    xml.write_bytes(renderer.render(params))
    xml_hash = shared.sha256(xml)
    snapshot = folder / 'diagnosis.qsth'
    old = ROOT / f'tmp/gvax_proliferation_sensitivity/{index}/diagnosis.qsth'
    if old.exists() and shared.QsthHeader.parse(old).params_hash == shared.wire_hash(xml_hash):
        shutil.copyfile(old, snapshot)
    else:
        runner = shared.CppRunner(shared.BINARY, shared.TEMPLATE, healthy_state_yaml=shared.HEALTHY, default_timeout_s=300)
        runner.dump_evolve_state(params, shared.wire_hash(xml_hash), snapshot, folder)
    snapshot_hash = shared.sha256(snapshot)
    defaults = DEFAULTS
    initial = None
    rows, failures = [], []
    for day in DAYS:
        for arm in ARMS:
            prefix = folder / f'{arm}_day{day}'
            try:
                used_cadence = 6
                trajectory, header, names, n_species = run_branch(params, xml, snapshot, xml_hash, snapshot_hash, prefix, arm, day, used_cadence)
                time = header.time_days
                if abs(time[0]) > 1e-9 or abs(time[-1]-day) > 1e-7:
                    raise ValueError('wrong integration horizon')
                if initial is None:
                    initial = trajectory[0, :n_species].copy()
                if not np.array_equal(initial, trajectory[0, :n_species]):
                    raise ValueError('starting species differ across branches')
                values, native_error = derive(trajectory, names, params, defaults)
                budget = integrate_budget(time, values['cancer_cells'], values)
                if budget['cancer_balance_relative_residual'] > BUDGET_TOLERANCE:
                    used_cadence = 1
                    trajectory, header, names, n_species = run_branch(params, xml, snapshot, xml_hash, snapshot_hash, prefix, arm, day, used_cadence)
                    time = header.time_days
                    if not np.array_equal(initial, trajectory[0, :n_species]):
                        raise ValueError('starting species differ after cadence refinement')
                    values, native_error = derive(trajectory, names, params, defaults)
                    budget = integrate_budget(time, values['cancer_cells'], values)
                if budget['cancer_balance_relative_residual'] > BUDGET_TOLERANCE:
                    raise ValueError(f'cancer mass-balance quadrature error {budget}')
                row = {'sample_index': index, 'arm': arm, 'day': day, 'initial_species_identical': True,
                       'xml_sha256': xml_hash, 'snapshot_sha256': snapshot_hash,
                       'trajectory_sha256': shared.sha256(prefix.with_suffix('.bin')), 'prefix': str(prefix),
                       'cadence_hours': used_cadence, 'saved_rows': len(time),
                       'native_death_flux_relative_error': native_error, **budget}
                for key, value in values.items():
                    row[f'{key}__baseline'] = float(value[0])
                    row[key] = float(value[-1])
                rows.append(row)
            except Exception as exc:
                failures.append({'sample_index': index, 'day': day, 'arm': arm, 'error': str(exc)})
    record = {'sample_index': index, 'manifest_hash': manifest_hash,
              'complete': len(rows) == len(DAYS)*len(ARMS), 'rows': rows, 'failures': failures}
    record_path.write_text(json.dumps(record, indent=2)+'\n')
    return record


def paired_contrasts(frame):
    if frame.duplicated(['sample_index', 'day', 'arm']).any():
        raise ValueError('duplicate endpoint branches')
    rows = []
    for (index, day), group in frame.groupby(['sample_index', 'day']):
        group = group.set_index('arm')
        for comparison, (treated, control) in COMPARISONS.items():
            if treated not in group.index or control not in group.index:
                continue
            a, b = group.loc[treated], group.loc[control]
            if a.cancer_cells__baseline != b.cancer_cells__baseline:
                raise ValueError('paired cancer baselines differ')
            row = {'sample_index': index, 'day': day, 'comparison': comparison,
                   'baseline_cancer_cells': a.cancer_cells__baseline}
            for key in ['cancer_cells', 'tumor_volume_ml', 'functional_cd8', 'total_cd8', 'treg', 'cd8_treg', 'cd8_killing', 'cancer_proliferation']:
                if min(a[key], b[key]) <= 0:
                    raise ValueError(f'nonpositive ratio endpoint {key}')
                row[f'{key}_relative_change_pct'] = float(100*(a[key]/b[key]-1))
                row[f'{key}_difference'] = float(a[key]-b[key])
            for key in FLUXES:
                row[f'cumulative_{key}_difference'] = a[f'cumulative_{key}']-b[f'cumulative_{key}']
            row['cancer_difference_from_budget'] = row['cumulative_cancer_proliferation_difference'] - sum(row[f'cumulative_{k}_difference'] for k in FLUXES[1:])
            row['additional_immune_killing_per_baseline_cancer'] = (row['cumulative_cd8_killing_difference']+row['cumulative_macrophage_killing_difference'])/a.cancer_cells__baseline
            rows.append(row)
    return pd.DataFrame(rows)


def reproduction_checks(frame):
    errors=[]
    references = pd.read_csv(OUT/'pex_counterfactual_endpoints.csv')
    references = references[references.case=='original'].set_index(['sample_index','arm'])
    nivo = pd.read_csv(OUT/'exhaustion_turnover_endpoints.csv')
    nivo = nivo[(nivo.case=='original') & (nivo.arm=='nivo')].set_index('sample_index')
    for _, row in frame[frame.day==21].iterrows():
        ref = nivo.loc[row.sample_index] if row.arm=='nivo' else references.loc[(row.sample_index,row.arm)]
        for endpoint in ['functional_cd8','total_cd8','treg','cd8_fraction','cd8_treg']:
            expected = float(ref[f'{endpoint}__day21'])
            errors.append(abs(row[endpoint]-expected)/max(abs(expected),1e-12))
    if errors and max(errors)>1e-6:
        raise ValueError(f'day21 reproduction failed: {max(errors)}')
    return {'n_endpoint_checks':len(errors),'maximum_relative_error':max(errors) if errors else None}


def first_sustained_day(time, condition, duration=3):
    """First of duration consecutive daily samples meeting a descriptive threshold."""
    time, condition = np.asarray(time), np.asarray(condition, bool)
    if len(time)!=len(condition) or duration<1:
        raise ValueError('invalid onset series')
    for i in range(len(time)-duration+1):
        if condition[i:i+duration].all():
            return float(time[i])
    return None


def daily_summaries(frame, theta):
    all_rows, onsets = [], []
    grid = np.arange(91, dtype=float)
    for index, group in frame[frame.day==90].groupby('sample_index'):
        paths={}
        for _, row in group.iterrows():
            tr,h,names,_=read_branch(Path(row.prefix))
            v,_=derive(tr,names,theta.loc[index].to_dict(),DEFAULTS)
            paths[row.arm]={key:np.interp(grid,h.time_days,values) for key,values in v.items()}
            for day in range(91):
                all_rows.append({'sample_index':index,'arm':row.arm,'day':day,
                                 **{key:float(values[day]) for key,values in paths[row.arm].items()}})
        for comparison,(a,b) in COMPARISONS.items():
            if a not in paths or b not in paths:
                continue
            conditions={'functional_cd8_up20pct':paths[a]['functional_cd8']>=1.2*paths[b]['functional_cd8'],
                        'cd8_killing_up20pct':paths[a]['cd8_killing']>=1.2*paths[b]['cd8_killing'],
                        'cancer_cells_down5pct':paths[a]['cancer_cells']<=.95*paths[b]['cancer_cells']}
            for key,condition in conditions.items():
                onsets.append({'sample_index':index,'comparison':comparison,'criterion':key,
                               'first_sustained_day':first_sustained_day(grid,condition)})
    daily=pd.DataFrame(all_rows)
    summary=[]
    for (arm,day),group in daily.groupby(['arm','day']):
        for key in daily.columns.difference(['sample_index','arm','day']):
            summary.append({'arm':arm,'day':day,'endpoint':key,'n_patients':len(group),**quantiles(group[key])})
    pd.DataFrame(summary).to_csv(OUT/'treatment_followup_trajectory_summary.csv',index=False)
    pd.DataFrame(onsets).to_csv(OUT/'treatment_followup_onsets.csv',index=False)
    # Daily paired effects on the same patients; marginal medians are never divided.
    effects=[]
    for (index,day),group in daily.groupby(['sample_index','day']):
        group=group.set_index('arm')
        for comparison,(a,b) in COMPARISONS.items():
            if a not in group.index or b not in group.index:
                continue
            for key in ['cancer_cells','tumor_volume_ml','functional_cd8','cd8_treg','cd8_killing']:
                effects.append({'sample_index':index,'day':day,'comparison':comparison,'endpoint':key,
                                'relative_change_pct':100*(group.loc[a,key]/group.loc[b,key]-1)})
    daily_effects=pd.DataFrame(effects)
    paired=[]
    for (comparison,day,key),group in daily_effects.groupby(['comparison','day','endpoint']):
        paired.append({'comparison':comparison,'day':day,'endpoint':key,'n_patients':len(group),**quantiles(group.relative_change_pct)})
    pd.DataFrame(paired).to_csv(OUT/'treatment_followup_daily_contrasts.csv',index=False)
    return pd.DataFrame(paired),pd.DataFrame(onsets)


def plot(daily, n_patients):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,2,figsize=(11,7.5),constrained_layout=True)
    colors={'gvax_vs_untreated':'#2166C1','gvax_vs_cy_only':'#B45F06','nivo_vs_gvax':'#444444'}
    titles={'functional_cd8':'A  Functional CD8 cells','cd8_killing':'B  CD8-mediated cancer killing rate',
            'cancer_cells':'C  Viable cancer cells','tumor_volume_ml':'D  Total tumor volume'}
    for ax,key in zip(axes.flat,titles):
        for comparison,color in colors.items():
            g=daily[(daily.comparison==comparison)&(daily.endpoint==key)].sort_values('day')
            transform = (lambda x: np.log2(1+np.asarray(x)/100)) if key in ('functional_cd8','cd8_killing') else (lambda x: np.asarray(x))
            labels={'gvax_vs_untreated':'GVAX + Cy vs untreated', 'gvax_vs_cy_only':'GVAX + Cy vs Cy alone', 'nivo_vs_gvax':'Added nivolumab'}
            ax.plot(g.day,transform(g['median']),color=color,label=labels[comparison])
            if comparison=='gvax_vs_cy_only':
                ax.fill_between(g.day,transform(g.q10),transform(g.q90),color=color,alpha=.14)
        ax.axhline(0,color='#999999',lw=.7)
        ax.axvline(21,color='#888888',lw=.8,ls='--')
        ax.set(title=titles[key],xlabel='Days after diagnosis',ylabel='Paired log2 fold change' if key in ('functional_cd8','cd8_killing') else 'Paired change relative to comparator (%)')
    axes[0,0].legend(fontsize=8)
    fig.suptitle(f'Unchanged single-course regimens: {n_patients} frozen patients\nLines: patient medians; shading: central 80% for vaccine-added effect',fontsize=12)
    fig.savefig(OUT/'treatment_followup.png',dpi=180)
    plt.close(fig)


def summarize(frame, records, manifest, theta):
    contrasts=paired_contrasts(frame)
    contrasts.to_csv(OUT/'treatment_followup_patient_contrasts.csv',index=False)
    summaries={}
    for (comparison,day),g in contrasts.groupby(['comparison','day']):
        numeric=[key for key in g.select_dtypes(include='number') if key not in ('sample_index','day')]
        summaries.setdefault(comparison,{})[str(day)]={'n_patients':len(g),**{key:quantiles(g[key]) for key in numeric},
            'fraction_patients_cancer_down5pct':float((g.cancer_cells_relative_change_pct<=-5).mean()),
            'fraction_patients_cancer_down20pct':float((g.cancer_cells_relative_change_pct<=-20).mean())}
    growth_balance={}
    growth_rows=[]
    for (arm,day),g in frame.groupby(['arm','day']):
        metrics={
            'cancer_change_from_diagnosis_pct':100*(g.cancer_cells/g.cancer_cells__baseline-1),
            'cd8_killing_as_pct_of_cancer_proliferation':100*g.cd8_killing/g.cancer_proliferation,
            'immune_killing_as_pct_of_cancer_proliferation':100*(g.cd8_killing+g.macrophage_killing)/g.cancer_proliferation,
            'total_death_as_pct_of_cancer_proliferation':100*(g.natural_death+g.cd8_killing+g.macrophage_killing)/g.cancer_proliferation,
            'cumulative_cd8_killing_as_pct_of_baseline_cancer':100*g.cumulative_cd8_killing/g.cancer_cells__baseline}
        growth_balance.setdefault(arm,{})[str(day)]={key:quantiles(value) for key,value in metrics.items()}
        growth_balance[arm][str(day)]['fraction_below_diagnosis_cancer_burden']=float((g.cancer_cells<g.cancer_cells__baseline).mean())
        for key,value in metrics.items():
            growth_rows.append({'arm':arm,'day':day,'metric':key,'n_patients':len(g),**quantiles(value)})
    pd.DataFrame(growth_rows).to_csv(OUT/'treatment_followup_growth_balance.csv',index=False)
    validations={'identical_starting_species':bool(frame.initial_species_identical.all()),
                 'maximum_native_death_flux_relative_error':float(frame.native_death_flux_relative_error.max()),
                 'maximum_cancer_balance_relative_residual':float(frame.cancer_balance_relative_residual.max()),
                 'day21_reproduction':reproduction_checks(frame)}
    failures=[f for record in records for f in record['failures']]
    report={'protocol':manifest,'n_patients_requested':len(theta),'n_successful_branches':len(frame),
            'n_complete_patients':sum(r['complete'] for r in records),'failures':failures,
            'scope':'one previously frozen posterior population; patient ranges are not posterior uncertainty',
            'validation':validations,'comparisons':summaries,'growth_balance':growth_balance,
            'endpoints_sha256':shared.sha256(OUT/'treatment_followup_endpoints.csv')}
    daily,onsets=daily_summaries(frame,theta)
    plot(daily, len(theta))
    report['onset_summary']={}
    for (comparison,criterion),g in onsets.groupby(['comparison','criterion']):
        reached=g.first_sustained_day.dropna()
        report['onset_summary'].setdefault(comparison,{})[criterion]={'n_patients':len(g),'n_reaching':len(reached),
            'reaching_fraction':float(len(reached)/len(g)),'day_among_reaching':quantiles(reached) if len(reached) else None}
    (OUT/'treatment_followup_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    lines=['# Single-course treatment follow-up','',
           'Question: does a short observation window explain immune expansion without cancer-cell control?',
           '',f"Patients: {len(theta)}; complete patients: {report['n_complete_patients']}; successful branches: {len(frame)}.",
           'Four exact horizons (21, 42, 60, 90 days), four arms, unchanged doses, no surgery or redosing.',
           'All ranges describe patients in one frozen posterior population.','',
           '| Comparison | Day | Functional CD8 change (%) | CD8 killing rate change (%) | Viable cancer change (%) | Total volume change (%) |',
           '| --- | --- | --- | --- | --- | --- |']
    for comparison,days in summaries.items():
        for day,g in days.items():
            vals=[g[f'{k}_relative_change_pct']['median'] for k in ('functional_cd8','cd8_killing','cancer_cells','tumor_volume_ml')]
            lines.append(f"| {comparison} | {day} | "+' | '.join(f'{v:+.3f}' for v in vals)+' |')
    lines += ['', '## Timing and growth interpretation', '']
    vaccine=summaries['gvax_vs_cy_only']
    onset=report['onset_summary']['gvax_vs_cy_only']
    for criterion,title in [('functional_cd8_up20pct','Functional CD8 increase of at least 20%'),('cd8_killing_up20pct','CD8 killing-rate increase of at least 20%'),('cancer_cells_down5pct','At least 5% fewer viable cancer cells')]:
        q=onset[criterion]
        timing=f"median day {q['day_among_reaching']['median']:.1f} among those reaching" if q['n_reaching'] else 'not reached'
        lines.append(f"- {title} versus Cy alone: {q['n_reaching']}/{q['n_patients']} patients; {timing}.")
    lines += ['', '| Day | Vaccine-added cancer change: median (80% patient range), % | Patients with at least 5% fewer cancer cells, % | Patients with at least 20% fewer cancer cells, % |', '| --- | --- | --- | --- |']
    for day,g in vaccine.items():
        q=g['cancer_cells_relative_change_pct']
        lines.append(f"| {day} | {q['median']:+.3f} ({q['q10']:+.3f}, {q['q90']:+.3f}) | {100*g['fraction_patients_cancer_down5pct']:.1f} | {100*g['fraction_patients_cancer_down20pct']:.1f} |")
    lines += ['', 'The increasing separation in viable cancer burden supports a delayed component of the vaccine effect. A relative reduction versus the control does not mean shrinkage below diagnosis.']
    g=growth_balance['gvax']['90']
    lines += [f"At day 90, the median cancer-cell burden under GVAX+Cy was {g['cancer_change_from_diagnosis_pct']['median']:+.1f}% relative to diagnosis; {100*g['fraction_below_diagnosis_cancer_burden']:.1f}% of patients were below diagnosis burden.",
              f"At that time, CD8 killing was a median {g['cd8_killing_as_pct_of_cancer_proliferation']['median']:.1f}% of the cancer proliferation rate, and combined CD8/macrophage killing was {g['immune_killing_as_pct_of_cancer_proliferation']['median']:.1f}%.",
              'Thus short follow-up explains part of the small day-21 effect, but longer follow-up alone does not typically produce regression under these single-course regimens. Growth remains substantial. These observations do not isolate a particular stromal or suppressive constraint.',
              'The next mechanistic experiments should distinguish limited absolute killing from compensating growth and test which modeled constraints determine that balance.', '']
    lines+=['','Validation:', '', '```json',json.dumps(validations,indent=2),'```','',
            'Growth and death budgets reconstruct native fluxes in cells/day. The exported R_Tcell rule is total cancer death, not CD8 killing alone.',
            'Integrals use saved trajectories and trapezoidal quadrature, with cadence refinement if mass-balance error exceeds 0.5% of initial/final burden or gross turnover.',
            'Daily onset thresholds are descriptive: a 20% increase in functional CD8 or CD8 killing, or a 5% reduction in viable cancer, maintained at three consecutive daily samples.',
            'Later endpoints project the original single-course regimens without surgery; they are not a clinical follow-up validation.',
            '', 'Reproduce: make paper-treatment-followup','']
    (OUT/'TREATMENT_FOLLOWUP_REVIEW.md').write_text('\n'.join(lines))
    print(json.dumps({'n_successful_branches':len(frame),'validation':validations,'comparisons':summaries},indent=2),flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--n',type=int,default=60)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text())
    if not 1<=args.n<=len(selection['sample_indices']) or args.workers<1:
        raise ValueError('invalid cohort or worker count')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:
        raise ValueError('released binary or patient pool changed')
    ids=selection['sample_indices'][:args.n]
    theta=pd.read_csv(theta_path).set_index('sample_index').loc[ids]
    manifest={'protocol':'unchanged-single-course-followup-v1','population_id':selection['population_id'],
              'script_sha256':shared.sha256(Path(__file__)),'shared_runner_sha256':shared.sha256(Path(shared.__file__)),
              'selection_sha256':shared.sha256(shared.SELECTION),'binary_sha256':shared.sha256(shared.BINARY),
              'theta_sha256':shared.sha256(theta_path),'template_sha256':shared.sha256(shared.TEMPLATE),
              'healthy_sha256':shared.sha256(shared.HEALTHY),'drugs_sha256':shared.sha256(shared.DRUGS),
              'model_rhs_sha256':shared.sha256(shared.MODEL/'cpp/qsp/ode/ODE_system.cpp'),
              'reference_endpoints_sha256':{n:shared.sha256(OUT/n) for n in ['pex_counterfactual_endpoints.csv','exhaustion_turnover_endpoints.csv']},
              'scenarios':check_scenarios(),'horizons_days':DAYS,'sample_indices':ids,
              'initial_cadence_hours':6,'refined_cadence_hours':1,'budget_tolerance':BUDGET_TOLERANCE,
              'onsets':{'functional_cd8_ratio':1.2,'cd8_killing_ratio':1.2,'cancer_cells_ratio':.95,'consecutive_daily_samples':3},
              'snapshot_policy':'one original-theta diagnosis snapshot; identical starting species across all arms and horizons'}
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    DATA.mkdir(parents=True,exist_ok=True)
    (DATA/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    records=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash):i for i in ids}
        for job in as_completed(futures):
            record=job.result()
            records.append(record)
            print(f"{len(records)}/{len(ids)} patient {record['sample_index']}: {len(record['rows'])}/16 branches, {len(record['failures'])} failures",flush=True)
    frame=pd.DataFrame([row for r in records for row in r['rows']]).sort_values(['sample_index','day','arm'])
    # Cache prefixes are operational paths, not part of the numerical endpoint table.
    frame.to_csv(OUT/'treatment_followup_endpoints.csv',index=False)
    summarize(frame,records,manifest,theta)
    if any(not r['complete'] for r in records):
        raise SystemExit('incomplete experiment: see explicit failures in summary')


if __name__=='__main__':
    main()
