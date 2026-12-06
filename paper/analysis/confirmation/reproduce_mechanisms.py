"""Resume selected mechanism experiments on an immutable patient selection.

Run with python -m paper.analysis.confirmation.reproduce_mechanisms --help.
Model equations and interventions are shared with the original pilot scripts.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import fcntl
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.experiments.treatment import treatment_followup as followup
from paper.analysis.experiments.stroma import collagen_vaccine_interaction as collagen
from paper.analysis.experiments.stroma import caf_state_experiment as caf
from paper.analysis.experiments.macrophages import macrophage_experiment as mac
from paper.analysis.experiments.stroma import stromal_barrier_comparison as barrier
from paper.analysis.experiments.nivolumab import pex_space_diagnostic as pex
from paper.analysis.native.build_pex_space_runner import build

ROOT = shared.ROOT
INPUTS = {'theta': ROOT/'artifacts/exact_treatment_pool/theta.csv',
          'binary': shared.BINARY, 'template': shared.TEMPLATE,
          'healthy': shared.HEALTHY, 'drugs': shared.DRUGS,
          'model_rhs': shared.MODEL/'cpp/qsp/ode/ODE_system.cpp'}
MEASURES = ('cancer_cells', 'tumor_volume_ml', 'collagen_mass', 'functional_cd8',
            'progenitor_cd8', 'terminal_cd8', 'combined_exhausted', 'total_cd8',
            'mycaf', 'icaf', 'macrophage_m1', 'macrophage_m2', 'caf_growth_support',
            'exhausted_fraction', 'exhausted_fraction_cd8', 'cd8_treg', 'cd8_fraction',
            'cxcl12_concentration', 'cd8_entry_access', 'cd8_entry_rate', 'central_cd8',
            'vascular_access', 'cd8_cancer_access')
ENV_KEYS = ('PDAC_PEX_SPACE_REFERENCE', 'PDAC_ANTIGEN_REFERENCE',
            'PDAC_CAF_GROWTH_REFERENCE', 'PDAC_COLLAGEN_GROWTH_REFERENCE',
            'PDAC_PEX_SOURCE_MODE', 'PDAC_PEX_SOURCE_RATE')


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix+'.new')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temp.replace(path)


def design(experiments, days, treatment_arms=None):
    original_arms=tuple(treatment_arms) if treatment_arms is not None else ('untreated','cy_only','gvax','nivo')
    if not original_arms or len(set(original_arms))!=len(original_arms) or not set(original_arms)<=set(followup.ARMS):
        raise ValueError('invalid treatment arms')
    cases = [('original', arm) for arm in original_arms]
    for experiment, names in experiments.items():
        if experiment == 'treatment':
            if names != ['original']: raise ValueError('unknown treatment cases')
            continue
        valid = {'collagen': {'production_50pct'}, 'caf': {'toward_iCAF', 'toward_myCAF'},
                 'macrophage': {'recruitment_tenth', 'M1_transition_4x'}, 'pex-space': {'space_replay'},
                 'stromal': {'cxcl12_tenth', 'combined_tenth'}}
        if experiment not in valid or not set(names) <= valid[experiment]:
            raise ValueError(f'unknown experiment/case: {experiment} {names}')
        arms = ('gvax', 'nivo') if experiment == 'pex-space' else ('cy_only', 'gvax')
        cases.extend((name, arm) for name in names for arm in arms)
    # Pinned-binary originals are independent numerical controls.
    required_arms={arm for _,arm in cases}
    if not required_arms<=set(original_arms):raise ValueError('treatment arms omit an intervention control')
    cases.extend(('production_control', arm) for arm in original_arms)
    return [(case, arm, day) for day in days for case, arm in cases]


def altered(params, case):
    if case in ('cxcl12_tenth', 'combined_tenth'): return barrier.intervention(params, case)
    if case == 'production_50pct': return collagen.intervention(params, .5)
    if case in ('toward_iCAF', 'toward_myCAF'): return caf.intervention(params, case)
    if case in ('recruitment_tenth', 'M1_transition_4x'): return mac.intervention(params, case)
    return dict(params)


def preflight(selection, allow_rebuilt=False):
    hashes = {}
    for key, path in INPUTS.items():
        if not path.is_file(): raise ValueError(f'missing {key}: {path}')
        hashes[key] = shared.sha256(path)
        if hashes[key] != selection['required_hashes'][key] and not (key == 'binary' and allow_rebuilt):
            raise ValueError(f'{key} differs from released input: {path}')
    for day in selection['protocol']['days']:
        for arm in followup.ARMS:
            if day not in followup.SCENARIOS[arm]: raise ValueError(f'unsupported exact horizon {day}')
            if not followup.SCENARIOS[arm][day].is_file(): raise ValueError('scenario missing')
    return hashes


def clean_env(reference=None):
    env = {k: v for k, v in os.environ.items() if not k.startswith('PDAC_')}
    if reference is not None: env['PDAC_PEX_SPACE_REFERENCE'] = str(reference)
    return env


def archive(prefix):
    source = prefix.with_suffix('.bin'); target = prefix.with_suffix('.bin.gz')
    with source.open('rb') as inp, target.open('wb') as out:
        with gzip.GzipFile(filename='', mode='wb', fileobj=out, compresslevel=1, mtime=0) as zipped:
            shutil.copyfileobj(inp, zipped)
    source.unlink()


def read_saved(prefix):
    if prefix.with_suffix('.bin').exists(): return followup.read_branch(prefix)
    with tempfile.NamedTemporaryFile(suffix='.bin', dir=prefix.parent) as temp:
        with gzip.open(prefix.with_suffix('.bin.gz'), 'rb') as inp:
            shutil.copyfileobj(inp, temp)
        temp.flush()
        raw, header = shared.read_binary_trajectory(Path(temp.name))
    species = prefix.with_suffix('.species.txt').read_text().splitlines()
    names = species + prefix.with_suffix('.comps.txt').read_text().splitlines() + prefix.with_suffix('.rules.txt').read_text().splitlines()
    if raw.shape[1] != len(names) or not np.isfinite(raw).all(): raise ValueError('invalid saved trajectory')
    return raw, header, names, len(species)


def archive_hashes(prefix):
    return {suffix: shared.sha256(prefix.with_suffix(suffix))
            for suffix in ('.bin.gz', '.species.txt', '.comps.txt', '.rules.txt')}


def validate_cache(prefix, record, simulation_id):
    if record.get('simulation_id') != simulation_id: return False
    if archive_hashes(prefix) != record['archive_hashes']: raise ValueError(f'corrupt cache: {prefix}')
    return True


def analyze(prefix, params, snapshot, reference):
    raw, header, names, ns = read_saved(prefix)
    t = header.time_days
    if t[0] != 0 or np.any(np.diff(t) <= 0): raise ValueError('invalid time grid')
    values, native_error, capacity_error = caf.derive(raw, names, params)
    mv, _ = mac.derive(raw, names, params); values.update(mv)
    absolute = (t + shared.QsthHeader.parse(snapshot).t_diagnosis_days)*86400
    pv, _ = pex.derive(raw, names, params, absolute, reference); values.update(pv)
    if not all(np.isfinite(v).all() for v in values.values()): raise ValueError('nonfinite derived output')
    budget = followup.integrate_budget(t, values['cancer_cells'], values)
    checks = {k: v for k, v in budget.items() if k.endswith('relative_residual')}
    checks.update(caf.caf_budgets(t, values)); checks.update(mac.macrophage_budgets(t, values))
    checks.update(pex.lineage_budgets(t, values))
    for state, prod, deg in [('collagen_mass', 'collagen_production', 'collagen_degradation'),
                              ('cxcl12_amount', 'cxcl12_production', 'cxcl12_degradation')]:
        checks[state+'_balance_relative_residual'] = barrier.balance_error(t, values, state, prod, deg)
    row = {k: float(values[k][-1]) for k in MEASURES}
    row.update(budget); row.update(checks)
    row.update(native_death_flux_relative_error=native_error, capacity_relative_error=capacity_error,
               initial_species_sha256=hashlib.sha256(raw[0, :ns].tobytes()).hexdigest(),
               endpoint_day=float(t[-1]), maximum_export_gap_hours=float(np.diff(t).max()*24))
    for k in ('pex_inflow', 'reinvigoration', 'progenitor_differentiation'):
        grid = np.r_[6., t[(t > 6) & (t < t[-1])], t[-1]]
        row['integrated_'+k+'_day6_end'] = float(np.trapezoid(np.interp(grid, t, values[k]), grid))
    return row, max(checks.values()), absolute, values['natural_space']


def run_patient(patient, pop, params, context):
    work, binary, hashes, analysis_id, branches, timeout = context
    index = patient['sample_index']; folder = work/str(index); folder.mkdir(parents=True, exist_ok=True)
    renderer = shared.ParamXMLRenderer(shared.TEMPLATE)
    xml = folder/'original.xml'; xml.write_bytes(renderer.render(params)); original_hash = shared.sha256(xml)
    snapshot = folder/'diagnosis.qsth'; snapshot_record = folder/'snapshot.json'
    evolve_id = digest({k: hashes[k] for k in ('binary', 'template', 'healthy')} | {'xml': original_hash})
    if snapshot_record.exists():
        old = json.loads(snapshot_record.read_text())
        if old['evolve_id'] != evolve_id or shared.sha256(snapshot) != old['sha256']:
            raise ValueError(f'snapshot cache differs: {snapshot}')
    else:
        runner = shared.CppRunner(shared.BINARY, shared.TEMPLATE, healthy_state_yaml=shared.HEALTHY, default_timeout_s=timeout)
        runner.dump_evolve_state(params, shared.wire_hash(original_hash), snapshot, folder)
        write_json(snapshot_record, {'evolve_id': evolve_id, 'sha256': shared.sha256(snapshot)})
    snapshot_hash = shared.sha256(snapshot)
    if shared.QsthHeader.parse(snapshot).params_hash != shared.wire_hash(original_hash):
        raise ValueError('snapshot not bound to original parameters')
    rows = []; failures = []; references = {}
    for case, arm, day in branches:
        try:
            changed = altered(params, case)
            branch_xml = folder/f'{case}.xml'; branch_xml.write_bytes(renderer.render(changed))
            prefix = folder/f'{case}__{arm}_day{day}'
            record_path = prefix.with_suffix('.json')
            replay = case == 'space_replay'
            reference = references[day][0] if replay else None
            refpath = references[day][1] if replay else None
            native = shared.BINARY if case == 'production_control' else binary
            # Every-step export for reference and all flux budgets. Solver step is independently capped by builder.
            simulation_id = digest({'binary': shared.sha256(native), 'xml': shared.sha256(branch_xml),
                'snapshot': snapshot_hash, 'scenario': shared.sha256(followup.SCENARIOS[arm][day]),
                'drugs': hashes['drugs'], 'reference': shared.sha256(refpath) if refpath else None,
                'cadence': 1e-6})
            old = json.loads(record_path.read_text()) if record_path.exists() else {}
            cached = validate_cache(prefix, old, simulation_id)
            if not cached:
                if shared.sha256(snapshot) != snapshot_hash: raise ValueError('snapshot changed')
                cmd = [str(native), '--param', str(branch_xml), '--initial-state', str(snapshot),
                    '--binary-out', str(prefix.with_suffix('.bin')), '--species-out', str(prefix.with_suffix('.species.txt')),
                    '--compartments-out', str(prefix.with_suffix('.comps.txt')), '--rules-out', str(prefix.with_suffix('.rules.txt')),
                    '--t-end-days', str(day), '--min-cadence-hours', '0.000001',
                    '--scenario', str(followup.SCENARIOS[arm][day]), '--drug-metadata', str(shared.DRUGS)]
                if changed == params: cmd.extend(['--params-hash', shared.wire_hash(original_hash)])
                proc = subprocess.run(cmd, capture_output=True, text=True, env=clean_env(refpath), timeout=timeout)
                prefix.with_suffix('.log').write_text(proc.stdout+proc.stderr)
                if proc.returncode: raise RuntimeError(proc.stderr[-1000:])
                archive(prefix)
            needs_reference = case == 'original' and arm == 'gvax'
            if cached and old.get('analysis_id') == analysis_id and not needs_reference:
                row = old['row']
            else:
                row, error, absolute, gate = analyze(prefix, changed, snapshot, reference)
                if abs(row['endpoint_day']-day) > 1e-7: raise ValueError('wrong exact horizon')
                # Production controls use adaptive original numerics. Dense branches must satisfy all budgets.
                if case != 'production_control' and error > followup.BUDGET_TOLERANCE:
                    raise ValueError(f'budget residual {error:.6g} exceeds {followup.BUDGET_TOLERANCE}')
                row.update(population_id=pop, sample_index=index, assignment_multiplicity=patient['assignment_multiplicity'],
                           case=case, arm=arm, day=day, prefix=str(prefix.relative_to(work)),
                           snapshot_sha256=snapshot_hash, xml_sha256=shared.sha256(branch_xml))
                if needs_reference:
                    if row['maximum_export_gap_hours'] > 1.001: raise ValueError('reference spacing exceeds one hour')
                    if gate.min() < 0 or gate.max() > 1: raise ValueError('reference gate outside unit interval')
                    ref = np.column_stack((absolute, gate)); path = folder/f'gvax_day{day}_space.tsv'
                    np.savetxt(path, ref, fmt='%.17g'); references[day] = (ref, path)
                write_json(record_path, {'simulation_id': simulation_id, 'analysis_id': analysis_id,
                    'archive_hashes': archive_hashes(prefix), 'row': row})
            rows.append(row)
        except Exception as exc:
            failures.append(dict(population_id=pop, sample_index=index, case=case, arm=arm, day=day, error=str(exc)))
    if rows and len({r['initial_species_sha256'] for r in rows}) != 1:
        failures.append(dict(population_id=pop, sample_index=index, error='starting species differ'))
    return rows, failures


def endpoint_control_error(current, baseline):
    errors=[]
    for measure in MEASURES:
        floor=1e-12 if measure in ('tumor_volume_ml', 'collagen_mass', 'exhausted_fraction',
                                  'exhausted_fraction_cd8', 'cd8_treg', 'cd8_fraction', 'cxcl12_concentration',
                                  'cd8_entry_access', 'vascular_access', 'cd8_cancer_access') else 1.
        errors.append(abs(float(current[measure])-float(baseline[measure]))/max(abs(float(baseline[measure])),floor))
    return max(errors)


def contrast_values(current, baseline):
    values={}
    for key in MEASURES:
        values[key+'_change_pct']=barrier.relative_change(current[key],baseline[key]) if key!='cancer_cells' or baseline[key]>=1 else None
    values['cancer_cells_difference']=float(current['cancer_cells']-baseline['cancer_cells'])
    values['comparison_cancer_below_one_cell']=bool(baseline['cancer_cells']<1)
    values['both_cancer_below_one_cell']=bool(current['cancer_cells']<1 and baseline['cancer_cells']<1)
    values['crossed_above_one_cell']=bool(current['cancer_cells']>=1 and baseline['cancer_cells']<1)
    return values


def paired_results(frame):
    effects = []; controls = []
    if frame.empty: return pd.DataFrame(), pd.DataFrame()
    for (pop, index, day), group in frame.groupby(['population_id', 'sample_index', 'day']):
        if group.duplicated(['case', 'arm']).any(): raise ValueError('duplicate branch')
        p = group.set_index(['case', 'arm'])
        for (case, arm), row in p.iterrows():
            if case == 'production_control' or (case == 'space_replay' and arm == 'gvax'):
                base = p.loc[('original', arm)]
                error = endpoint_control_error(row, base)
                controls.append(dict(population_id=pop, sample_index=index, day=day, case=case, arm=arm, maximum_relative_error=error))
            if case == 'production_control': continue
            base_key = ('original', arm) if case != 'original' else {'gvax': ('original', 'cy_only'), 'nivo': ('original', 'gvax')}.get(arm)
            if base_key is None or base_key not in p.index: continue
            base = p.loc[base_key]
            result = dict(population_id=pop, sample_index=index, assignment_multiplicity=row.assignment_multiplicity,
                          day=day, case=case, arm=arm, comparison=f'{case}:{arm}_vs_{base_key[0]}:{base_key[1]}')
            result.update(contrast_values(row, base))
            effects.append(result)
        # The combined perturbation must be compared with both single perturbations.
        for arm in ('cy_only','gvax'):
            if ('combined_tenth',arm) in p.index:
                for baseline_case in ('production_50pct','cxcl12_tenth'):
                    a,b=p.loc[('combined_tenth',arm)],p.loc[(baseline_case,arm)]
                    effects.append(dict(population_id=pop,sample_index=index,assignment_multiplicity=a.assignment_multiplicity,
                        day=day,case='combined_tenth',arm=arm,
                        comparison=f'combined_tenth:{arm}_vs_{baseline_case}:{arm}',**contrast_values(a,b)))
        for case in ('production_50pct','cxcl12_tenth','combined_tenth'):
            if (case,'gvax') in p.index and (case,'cy_only') in p.index:
                a,b=p.loc[(case,'gvax')],p.loc[(case,'cy_only')]
                effects.append(dict(population_id=pop,sample_index=index,assignment_multiplicity=a.assignment_multiplicity,
                    day=day,case=case,arm='gvax',comparison=f'{case}:gvax_vs_{case}:cy_only',**contrast_values(a,b)))
        # Within-case treatment effects distinguish intervention benefit from added drug benefit.
        for case in ('space_replay',):
            if (case, 'nivo') in p.index and (case, 'gvax') in p.index:
                a, b = p.loc[(case, 'nivo')], p.loc[(case, 'gvax')]
                result = dict(population_id=pop, sample_index=index, assignment_multiplicity=a.assignment_multiplicity,
                              day=day, case=case, arm='nivo', comparison='space_replay:nivo_vs_space_replay:gvax')
                result.update(contrast_values(a, b))
                effects.append(result)
    return pd.DataFrame(effects), pd.DataFrame(controls)


def summarize_effects(effects):
    rows = []
    if effects.empty: return pd.DataFrame()
    for keys, group in effects.groupby(['population_id', 'day', 'comparison']):
        for measure in [c for c in effects if c.endswith('_change_pct') or c=='cancer_cells_difference']:
            all_values=group[measure].to_numpy(dtype=float)
            defined=np.isfinite(all_values)
            a=all_values[defined]; weights=group.assignment_multiplicity.to_numpy().astype(int)[defined]
            quantiles=followup.quantiles(a) if len(a) else dict(q10=None,median=None,q90=None)
            rows.append(dict(zip(('population_id', 'day', 'comparison'), keys)) | dict(
                measure=measure, n_unique=len(group), n_defined=len(a), **quantiles,
                fraction_decreased=float(np.mean(a<0)) if len(a) else None,
                assignment_weighted_median=float(np.median(np.repeat(a,weights))) if len(a) else None,
                assignment_weighted_fraction_decreased=float(np.average(a<0,weights=weights)) if len(a) else None,
                n_comparison_cancer_below_one_cell=int(group.get('comparison_cancer_below_one_cell',pd.Series(False,index=group.index)).sum()),
                n_both_cancer_below_one_cell=int(group.get('both_cancer_below_one_cell',pd.Series(False,index=group.index)).sum()),
                n_crossed_above_one_cell=int(group.get('crossed_above_one_cell',pd.Series(False,index=group.index)).sum())))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--selection', type=Path, default=ROOT/'paper/analysis/confirmation/selections/selection_posterior_v2.json')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--timeout', type=int, default=600)
    parser.add_argument('--limit-patients', type=int, help='Smoke run only. Does not change the frozen selection.')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--allow-rebuilt-binary', action='store_true', help='Allow platform-specific executable hash. Scientific input hashes remain mandatory.')
    args = parser.parse_args()
    if args.workers < 1 or (args.limit_patients is not None and args.limit_patients < 1): parser.error('positive workers/patient limit required')
    selection = json.loads(args.selection.read_text()); hashes = preflight(selection, args.allow_rebuilt_binary)
    protocol = selection['protocol']; branches = design(protocol['experiments'], protocol['days'], protocol.get('treatment_arms'))
    patients = [(p['population_id'], patient) for p in selection['populations'] for patient in p['patients']]
    if args.limit_patients: patients = patients[:args.limit_patients]
    print(json.dumps({'n_patients': len(patients), 'n_branches': len(patients)*len(branches), 'input_hashes': hashes}, indent=2), flush=True)
    if args.dry_run: return
    args.output_dir.mkdir(parents=True, exist_ok=True); args.work_dir.mkdir(parents=True, exist_ok=True)
    lock = (args.work_dir/'.runner.lock').open('a')
    try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError: raise ValueError('another runner is using this work directory')
    if args.output_dir.resolve() == args.work_dir.resolve(): raise ValueError('separate raw work and result directories required')
    identity = dict(selection_sha256=shared.sha256(args.selection), patients=patients,
                    input_hashes=hashes, branches=branches,
                    scenario_hashes={f'{arm}:day{day}': shared.sha256(followup.SCENARIOS[arm][day]) for _, arm, day in branches})
    identity_path = args.output_dir/'design.json'
    if identity_path.exists() and digest(json.loads(identity_path.read_text())) != digest(identity):
        raise ValueError('output directory belongs to another design. Choose another output directory.')
    write_json(identity_path, identity)
    binary = build()
    write_json(args.output_dir/'diagnostic_build.json',json.loads((binary.parent/'build_manifest.json').read_text()))
    source_files = [Path(__file__), Path(shared.__file__), Path(followup.__file__), Path(collagen.__file__),
                    Path(caf.__file__), Path(mac.__file__), Path(barrier.__file__), Path(pex.__file__)]
    source_hashes = {str(p.relative_to(ROOT)): shared.sha256(p) for p in source_files}
    analysis_id = digest(source_hashes)
    versions = {name: importlib.metadata.version(name) for name in ('numpy', 'pandas', 'scipy', 'PyYAML', 'pyarrow', 'matplotlib', 'qsp-hpc-tools', 'qsp-codegen')}
    commits = {}
    for name, checkout in [('paper', ROOT), ('model', shared.MODEL), ('qsp-hpc-tools', ROOT.parent/'qsp-hpc-tools'), ('qsp-codegen', ROOT.parent/'qsp-codegen')]:
        proc = subprocess.run(['git', '-C', str(checkout), 'rev-parse', 'HEAD'], capture_output=True, text=True)
        commits[name] = proc.stdout.strip() if proc.returncode == 0 else None
    write_json(args.output_dir/'manifest.json', identity | dict(analysis_source_hashes=source_hashes, git_commits=commits,
        versions=versions, diagnostic_binary_sha256=shared.sha256(binary), smoke_run=bool(args.limit_patients)))
    theta = pd.read_csv(INPUTS['theta']).set_index('sample_index')
    context = (args.work_dir.resolve(), binary, hashes, analysis_id, branches, args.timeout)
    rows = []; failures = []; complete_ids = set()
    # Only patients with the entire requested design enter paired summaries.
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_patient, patient, pop, theta.loc[patient['sample_index']].to_dict(), context): (pop, patient['sample_index']) for pop, patient in patients}
        for number, future in enumerate(as_completed(futures), 1):
            pop, index = futures[future]
            try:
                r, f = future.result(); rows.extend(r); failures.extend(f)
                if not f and len(r) == len(branches): complete_ids.add((pop, index))
            except Exception as exc: failures.append(dict(population_id=pop, sample_index=index, error=str(exc)))
            print(f'{number}/{len(patients)} patients processed, {len(failures)} failures', flush=True)
            pd.DataFrame(rows).to_csv(args.output_dir/'endpoints.csv', index=False)
            write_json(args.output_dir/'failures.json', failures)
    frame = pd.DataFrame(rows)
    complete = frame.loc[[(int(r.population_id), int(r.sample_index)) in complete_ids for r in frame.itertuples()]] if len(frame) else frame
    diagnostic_rows=frame[frame.case!='production_control'] if len(frame) else frame
    expected_diagnostic=sum(case!='production_control' for case,_,_ in branches)
    diagnostic_ids=set()
    if len(diagnostic_rows):
        diagnostic_ids={key for key,count in diagnostic_rows.groupby(['population_id','sample_index']).size().items() if count==expected_diagnostic}
        invalid_ids={(f['population_id'],f['sample_index']) for f in failures if f.get('case')!='production_control'}
        diagnostic_ids-=invalid_ids
    sensitivity=diagnostic_rows.loc[[(int(r.population_id),int(r.sample_index)) in diagnostic_ids for r in diagnostic_rows.itertuples()]] if len(diagnostic_rows) else diagnostic_rows
    sensitivity_effects,_=paired_results(sensitivity)
    sensitivity_effects.to_csv(args.output_dir/'paired_effects_diagnostic_complete.csv',index=False)
    summarize_effects(sensitivity_effects).to_csv(args.output_dir/'population_summary_diagnostic_complete.csv',index=False)
    effects, controls = paired_results(complete)
    effects.to_csv(args.output_dir/'paired_effects.csv', index=False)
    controls.to_csv(args.output_dir/'numerical_controls.csv', index=False)
    summarize_effects(effects).to_csv(args.output_dir/'population_summary.csv', index=False)
    controls_pass = not controls.empty and bool((controls.maximum_relative_error <= .001).all())
    status = dict(n_selected=len(patients), n_complete=len(complete_ids), n_diagnostic_complete=len(diagnostic_ids), n_failures=len(failures),
                  numerical_controls_pass=controls_pass, complete=len(complete_ids) == len(patients) and controls_pass)
    write_json(args.output_dir/'status.json', status); print(json.dumps(status, indent=2), flush=True)
    if not status['complete']: raise SystemExit(1)


if __name__ == '__main__': main()
