"""Stage or run the three Rockfish simulation arrays for a Bayes rebuild.

Uses the pinned worker sources and newly compiled binary, without updating a
shared checkout, installing packages, or pruning existing simulation pools.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import yaml

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def run_task(path):
    plan = json.loads(path.read_text())
    for name, value in plan['input_sha256'].items():
        if sha(name) != value:
            raise ValueError(f'Changed simulation input: {name}')
    from qsp_hpc.batch.cpp_batch_worker import run_chunk, run_fused_chunk
    task = int(os.environ['SLURM_ARRAY_TASK_ID'])
    config = plan['worker']
    arms = config.get('scenarios', [config])
    outputs = [Path(config['simulation_pool_path']) / a['simulation_pool_id'] /
               a['batch_subdir'] / f'chunk_{task:03d}.parquet' for a in arms]
    if any(p.exists() for p in outputs):
        raise FileExistsError('This simulation chunk already has output')
    (run_fused_chunk if 'scenarios' in config else run_chunk)(config, task)
    receipt = dict(inputs=plan['input_sha256'], outputs={str(p): sha(p) for p in outputs},
                   job=os.environ.get('SLURM_JOB_ID'), plan_sha256=sha(path))
    path.with_name(f'{path.stem}-task-{task}.json').write_text(json.dumps(receipt, indent=2) + '\n')


def stage(work, smoke=False, submit=False):
    config = json.loads((work / 'build/config.json').read_text())
    model = Path(config['roots']['qspio-pdac'])
    binary = work / 'simulator-build/qsp_sim'
    if not binary.is_file():
        raise FileNotFoundError('Run the simulator-build stage first')
    destination = work / ('build/simulation-smoke' if smoke else 'build/simulation')
    destination.mkdir()  # Separate, immutable plans and output tags for smoke/full runs.
    paths = dict(binary_path=str(binary), template_path=str(model / 'resources/cpp/param_all.xml'),
                 drug_metadata_yaml=str(model / 'resources/cpp/drug_metadata.yaml'),
                 healthy_state_yaml=str(model / 'resources/cpp/healthy_state.yaml'))
    healthy = yaml.safe_load(Path(paths['healthy_state_yaml']).read_text())
    healthy['evolve']['diagnostic_bounds'] = True
    bounds = destination / 'healthy_state_bounds.yaml'
    bounds.write_text(yaml.safe_dump(healthy, sort_keys=False))
    arms = ('baseline_no_treatment', 'clinical_progression',
            'gvax_neoadjuvant_zheng2022', 'gvax_nivo_neoadjuvant_zheng2022')
    batches = []
    for kind, pool, active, suffix in [('training', 'data/rockfish/pool', arms, ''),
            ('reference', 'data/rockfish/selected_flow/pool', arms[:1], '_reference'),
            ('bounds', 'data/rockfish/pool', ('diagnosis_bounds',), '')]:
        total = json.loads((work / pool / 'pool_meta.json').read_text())['n_total']
        n = min(total, 16) if smoke else total
        tag = config['tag'] + ('_smoke' if smoke else '') + suffix
        worker = dict(paths, param_csv=str(work / pool / 'theta.csv'), n_simulations=n,
            seed=2025, jobs_per_chunk=128, t_end_days=70., min_cadence_hours=12.,
            simulation_pool_path=config['pool_root'], max_workers=4, per_sim_timeout_s=900.,
            evolve_cache_root=None)
        scenarios = []
        for arm in active:
            # The methods-paper growth readout uses the first 90 days. The
            # application paper's day-21 override is only for exact treatment.
            scenario = model / 'scenarios' / f'{"baseline_no_treatment" if kind == "bounds" else arm}.yaml'
            if arm == 'clinical_progression':
                simulation = yaml.safe_load(scenario.read_text())['sim_config']
                if simulation.get('time_units') != 'day' or float(simulation['stop_time']) < 90:
                    raise ValueError('Methods-paper clinical growth requires at least 90 days')
            scenarios.append(dict(name=arm, simulation_pool_id=tag + '_' + arm, batch_subdir='batch_rebuild',
                                  scenario_yaml=str(scenario), drug_metadata_yaml=paths['drug_metadata_yaml']))
        if kind == 'bounds':
            worker.update(scenarios[0], scenario='diagnosis_bounds', healthy_state_yaml=str(bounds),
                          t_end_days=1., min_cadence_hours=24.)
        else:
            worker['scenarios'] = scenarios
            worker['t_end_days'] = max(float(yaml.safe_load(Path(s['scenario_yaml']).read_text())['sim_config']['stop_time']) for s in scenarios)
        inputs = [Path(worker[k]) for k in ('binary_path', 'template_path', 'param_csv', 'healthy_state_yaml', 'drug_metadata_yaml')]
        inputs += [Path(s['scenario_yaml']) for s in scenarios]
        # Pin all worker/model code, not just its entry point.
        for owner in ('qsp-hpc-tools', 'qsp-codegen', 'qspio-pdac', 'pdac-paper'):
            inputs += [Path(config['roots'][owner]) / p for p in config['sources'][owner]['files']]
        plan = destination / f'{kind}.json'
        plan.write_text(json.dumps(dict(worker=worker, input_sha256={str(p): sha(p) for p in inputs}), indent=2) + '\n')
        script = destination / f'{kind}.sbatch'
        pythonpath = os.pathsep.join([config['roots']['qsp-hpc-tools'], str(Path(config['roots']['qsp-codegen']) / 'src')])
        site_directives = [f'#SBATCH --{option}=' + shlex.quote(os.environ[key])
            for key, option in [('SBATCH_ACCOUNT', 'account'), ('SBATCH_PARTITION', 'partition'),
                                ('SBATCH_QOS', 'qos'), ('SBATCH_CONSTRAINT', 'constraint'),
                                ('SBATCH_RESERVATION', 'reservation')]
            if os.environ.get(key)]
        modules = shlex.split(os.environ.get('QSP_MODULES', ''))
        script.write_text('\n'.join(['#!/bin/bash', *site_directives,
            '#SBATCH --cpus-per-task=4', '#SBATCH --mem=8G', '#SBATCH --time=12:00:00',
            f'#SBATCH --array=0-{math.ceil(n / 128)-1}%16', '#SBATCH --job-name=bayes_' + kind,
            '#SBATCH --output=' + str(destination / f'{kind}-%A_%a.log'), 'set -euo pipefail',
            shlex.join(['module', 'load', *modules]) if modules else ':', 'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1',
            'export PYTHONPATH=' + shlex.quote(pythonpath),
            shlex.join([config['prep_python'], str(ROOT / 'scripts/bayes_simulations.py'), '--task', str(plan)])]) + '\n')
        batches.append({'plan': str(plan), 'tasks': math.ceil(n / 128)})
        if submit:
            job = subprocess.check_output(['sbatch', '--parsable', str(script)], text=True).strip()
            (destination / f'{kind}.job').write_text(job + '\n')
            print(kind, job)
        else:
            print(shlex.join(['sbatch', str(script)]))
    (destination / 'plan.json').write_text(json.dumps(batches, indent=2) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work', type=Path)
    ap.add_argument('--task', type=Path)
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--submit', action='store_true')
    args = ap.parse_args()
    if args.task:
        run_task(args.task)
    elif args.work:
        stage(args.work.resolve(), args.smoke, args.submit)
    else:
        ap.error('Specify --work or --task')


if __name__ == '__main__':
    main()
