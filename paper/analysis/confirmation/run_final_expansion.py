"""Run the approved nested expansion without editing the frozen 60-patient runner.

Original endpoint rows are reused byte-provenance-checked, and original reviewed
exclusions are carried forward. Only newly selected patients are simulated.
Scientific analysis hashes must match the parent run before cached rows can be
used. The 125 subset is a fixed prefix of the 250 selection.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import fcntl
import json
from pathlib import Path
import shutil
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.storage import run_patient as storage_runner
from paper.analysis.storage import retention, measure_reduced_outputs
common,shared=final.common,final.shared


def scientific_source_id():
    modules=[final,common,final.caf_replay,final.col_replay,final.sources,final.caf,final.mac,final.barrier,final.pex,final.followup,shared]
    return common.digest({str(Path(m.__file__).relative_to(shared.ROOT)):shared.sha256(Path(m.__file__)) for m in modules})


def execute(selection_path,catalog_path,q,work,out,workers=4,limit_new=None):
    selection=json.loads(selection_path.read_text());catalog=json.loads(catalog_path.read_text());pop=selection['population_id'];key=f'{q}:{pop}'
    if scientific_source_id()!=catalog['scientific_source_id']:raise ValueError('frozen scientific analysis code differs from parent')
    if selection['parent_catalog_sha256']!=shared.sha256(catalog_path):raise ValueError('parent catalog changed')
    theta_path=selection_path.parent/'theta.csv'
    if shared.sha256(theta_path)!=selection['theta_sha256']:raise ValueError('expanded parameter table changed')
    binary=final.native.BUILD/'qsp_sim_final_mechanisms'
    if shared.sha256(binary)!=catalog['diagnostic_binary_sha256'] or shared.sha256(shared.BINARY)!=catalog['production_binary_sha256']:raise ValueError('frozen executable changed')
    common.preflight(selection,allow_rebuilt=True)
    parent=Path(catalog['parent_run'])/'results'/f'q{q}'/str(pop)
    if shared.sha256(parent/'endpoints.csv')!=catalog['parent_endpoint_sha256'][key] or shared.sha256(parent/'failures.json')!=catalog['parent_failure_sha256'][key]:raise ValueError('parent endpoints or failures changed')
    parent_frame=pd.read_csv(parent/'endpoints.csv');retained=selection['patients'][:60]
    if [p['sample_index'] for p in retained]!=[p['sample_index'] for p in catalog['populations'][pop]['patients']]:raise ValueError('retained patient order changed')
    patients=selection['patients'][60:]
    if limit_new is not None:patients=[p for p in patients if Path(p['snapshot']).exists()][:limit_new]
    out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    lock=(work/f'.expansion-q{q}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    design=final.branches(q);source_id=catalog['scientific_source_id'];carry=set(catalog['carry_exclusions'][key])
    identity=dict(selection_sha256=shared.sha256(selection_path),catalog_sha256=shared.sha256(catalog_path),scientific_source_id=source_id,
        wrapper_sha256=shared.sha256(Path(__file__)),storage_sha256={m.__name__:shared.sha256(Path(m.__file__)) for m in (storage_runner,retention,measure_reduced_outputs)},question=q,branches=design,nesting=[20,40,60,125,250],n_new_requested=len(patients),
        parent_endpoint_sha256=catalog['parent_endpoint_sha256'][key],carry_exclusions=sorted(carry),new_patient_ids=[p['sample_index'] for p in patients],smoke_run=limit_new is not None)
    path=out/'design.json'
    if path.exists() and common.digest(json.loads(path.read_text()))!=common.digest(identity):raise ValueError('expansion output identity differs')
    common.write_json(path,identity)
    theta=pd.read_csv(theta_path).set_index('sample_index');rows=parent_frame.to_dict('records')
    failures=json.loads((parent/'failures.json').read_text())
    def run(patient):
        if shutil.disk_usage(work).free<50*1024**3:raise RuntimeError('STORAGE_GUARD: less than 50 GiB free; resume after storage review')
        if not Path(patient['snapshot']).exists():return [],[dict(population_id=pop,sample_index=patient['sample_index'],error=patient.get('preparation_error','diagnosis state unresolved'))]
        return storage_runner.run_patient(patient,pop,theta.loc[patient['sample_index']].to_dict(),work/str(patient['sample_index']),Path(patient['snapshot']),binary,design,source_id)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(run,p):p for p in patients}
        for number,future in enumerate(as_completed(futures),1):
            patient=futures[future]
            try:r,f=future.result();rows.extend(r);failures.extend(f)
            except Exception as exc:
                if 'STORAGE_GUARD' in str(exc):raise
                failures.append(dict(population_id=pop,sample_index=patient['sample_index'],error=str(exc)))
            pd.DataFrame(rows).to_csv(out/'endpoints.csv',index=False);common.write_json(out/'failures.json',failures)
            print(f'Q{q} population {pop}: {number}/{len(patients)} new patients, {len(failures)} recorded failures',flush=True)
    frame=pd.DataFrame(rows);effects,controls=final.compare(frame)
    effects.to_csv(out/'paired_effects_all_completed.csv',index=False);controls.to_csv(out/'numerical_controls.csv',index=False)
    invalid=carry|{f['sample_index'] for f in failures}
    if len(controls):invalid.update(map(int,controls.loc[controls.maximum_relative_error>.001,'sample_index']))
    counts=frame.groupby('sample_index').size();invalid.update(map(int,counts[counts!=len(design)].index))
    requested={p['sample_index'] for p in retained+patients};invalid|=requested-set(map(int,counts.index))
    primary=effects[~effects.sample_index.isin(invalid)];primary.to_csv(out/'paired_effects.csv',index=False)
    summaries=[]
    for target in [20,40,60,125,250]:
        if target>60+len(patients):continue
        f=common.summarize_effects(primary[primary.patient_order<target]);f['nested_patient_target']=target;summaries.append(f)
    pd.concat(summaries,ignore_index=True).to_csv(out/'population_summary.csv',index=False)
    new_ids={p['sample_index'] for p in patients}
    new_controls=controls[controls.sample_index.isin(new_ids)] if len(controls) else controls
    status=dict(n_successful_new=len(new_ids-invalid),n_new_failures=sum(f['sample_index'] in new_ids for f in failures),
        new_numerical_controls_pass=not new_controls.empty and bool((new_controls.maximum_relative_error<=.001).all()),question=q,population_id=pop,n_selected=60+len(patients),n_retained=60,n_new=len(patients),n_primary=len(requested-invalid),n_failures=len(failures),
        n_branches=len(frame),excluded_sample_indices=sorted(map(int,invalid)),carry_excluded_sample_indices=sorted(carry),
        numerical_controls_pass=not controls.empty and bool((controls.maximum_relative_error<=.001).all()),
        complete=len(frame)==len(requested)*len(design) and not failures and not invalid,execution_finished=True)
    common.write_json(out/'status.json',status);print(json.dumps(status),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--selection',type=Path,required=True);p.add_argument('--parent-catalog',type=Path,required=True)
    p.add_argument('--question',type=int,choices=range(1,7),required=True);p.add_argument('--work-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4);p.add_argument('--limit-new',type=int)
    args=p.parse_args();execute(args.selection,args.parent_catalog,args.question,args.work_dir,args.output_dir,args.workers,args.limit_new)


if __name__=='__main__':main()
