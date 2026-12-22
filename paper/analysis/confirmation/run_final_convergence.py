"""Run frozen numerical-review patients at 3600/1800/900-second step caps.

Uses a separate work/output tree and never edits the original run. Failed
production diagnosis states receive source-off dense diagnosis attempts at all
three step caps, with state/clock checks. Recovered states remain sensitivity
results until reviewed; the original primary exclusions stay unchanged.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.storage import run_patient as storage_runner, retention, measure_reduced_outputs
common,shared=final.common,final.shared
STEPS=(3600,1800,900)


def relative_error(a,b,columns):
    return max(abs(float(a[k])-float(b[k]))/max(abs(float(b[k])),1.) for k in columns)


def recover_diagnosis(task,params,binary,work):
    work.mkdir(parents=True,exist_ok=True);xml=work/'original.xml'
    xml.write_bytes(shared.ParamXMLRenderer(shared.TEMPLATE).render(params));xmlhash=shared.sha256(xml)
    states={};initials={};failures=[]
    for step in STEPS:
        folder=work/str(step);folder.mkdir(exist_ok=True);snapshot=folder/'diagnosis.qsth'
        env=common.clean_env();env['PDAC_DIAGNOSTIC_MAX_STEP_SECONDS']=str(step)
        identity=dict(binary=shared.sha256(binary),xml=xmlhash,healthy=shared.sha256(shared.HEALTHY),step=step)
        record=folder/'identity.json'
        try:
            if record.exists():
                old=json.loads(record.read_text())
                if old['identity']!=identity or shared.sha256(snapshot)!=old['snapshot_sha256']:raise ValueError('diagnosis recovery cache changed')
            else:
                cmd=[str(binary),'--param',str(xml),'--evolve-to-diagnosis',str(shared.HEALTHY),
                    '--dump-state',str(snapshot),'--params-hash',shared.wire_hash(xmlhash)]
                proc=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=1800)
                (folder/'diagnosis.log').write_text(proc.stdout+proc.stderr)
                if proc.returncode:raise RuntimeError(proc.stderr[-2000:])
                common.write_json(record,dict(identity=identity,snapshot_sha256=shared.sha256(snapshot)))
            header=shared.QsthHeader.parse(snapshot)
            if header.params_hash!=shared.wire_hash(xmlhash):raise ValueError('diagnosis binding failed')
            prefix=folder/'initial_probe'
            cmd=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),'--params-hash',shared.wire_hash(xmlhash),
                '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
                '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
                '--t-end-days','0.000001','--min-cadence-hours','0.000001']
            proc=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=120)
            prefix.with_suffix('.log').write_text(proc.stdout+proc.stderr)
            if proc.returncode:raise RuntimeError(proc.stderr[-1000:])
            row,_,_,v=final.analyze(prefix,params,snapshot,'original')
            initials[step]={k:float(v[k][0]) for k in common.MEASURES}
            states[step]=dict(path=str(snapshot.resolve()),sha256=shared.sha256(snapshot),diagnosis_days=header.t_diagnosis_days,diameter_cm=header.vt_diameter_cm)
        except Exception as exc:failures.append(dict(step=step,error=str(exc)))
    checks=[]
    if len(states)==3:
        for coarse,fine in ((3600,1800),(1800,900),(3600,900)):
            clock=abs(states[coarse]['diagnosis_days']-states[fine]['diagnosis_days'])/max(abs(states[fine]['diagnosis_days']),1.)
            checks.append(dict(coarse=coarse,fine=fine,endpoint_error=common.endpoint_control_error(initials[coarse],initials[fine]),diagnosis_clock_relative_error=clock))
    passed=len(states)==3 and all(c['endpoint_error']<=.001 and c['diagnosis_clock_relative_error']<=.001 for c in checks)
    report=dict(states=states,initial_measures=initials,checks=checks,failures=failures,converged=passed)
    common.write_json(work/'diagnosis_review.json',report)
    return Path(states[900]['path']) if passed else None,report


def compare_steps(frame):
    rows=[]
    if frame.empty:return pd.DataFrame()
    for key,g in frame.groupby(['case','arm','day']):
        p=g.set_index('step_seconds')
        for coarse,fine in ((3600,1800),(1800,900),(3600,900)):
            if coarse not in p.index or fine not in p.index:continue
            a,b=p.loc[coarse],p.loc[fine]
            rows.append(dict(case=key[0],arm=key[1],day=key[2],coarse_step=coarse,fine_step=fine,
                endpoint_relative_error=common.endpoint_control_error(a,b),
                integrated_cancer_flux_relative_error=relative_error(a,b,['cumulative_'+k for k in final.followup.FLUXES]),
                cancer_cells_difference=float(a.cancer_cells-b.cancer_cells),
                cancer_relative_error=abs(float(a.cancer_cells-b.cancer_cells))/max(abs(float(b.cancer_cells)),1.)))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--plan',type=Path,required=True);p.add_argument('--task-index',type=int,required=True)
    p.add_argument('--theta',type=Path,required=True);p.add_argument('--work-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True);p.add_argument('--reduced-storage',action='store_true')
    args=p.parse_args();plan=json.loads(args.plan.read_text());task=plan['tasks'][args.task_index];patient=task['patient'];pop=task['population_id']
    if shared.sha256(args.theta)!=task['theta_sha256']:raise ValueError('review theta changed')
    binary=final.native.BUILD/'qsp_sim_final_mechanisms'
    params=pd.read_csv(args.theta).set_index('sample_index').loc[patient['sample_index']].to_dict()
    work=args.work_dir/str(args.task_index);out=args.output_dir/str(args.task_index);out.mkdir(parents=True,exist_ok=True)
    identity=dict(plan_sha256=shared.sha256(args.plan),task_index=args.task_index,task=task,binary_sha256=shared.sha256(binary),
        script_sha256=shared.sha256(Path(__file__)),analysis_sha256=shared.sha256(Path(final.__file__)),
        reduced_storage=args.reduced_storage,storage_sha256={m.__name__:shared.sha256(Path(m.__file__)) for m in (storage_runner,retention,measure_reduced_outputs)} if args.reduced_storage else None)
    manifest=out/'manifest.json'
    if manifest.exists() and common.digest(json.loads(manifest.read_text()))!=common.digest(identity):raise ValueError('review output belongs to different inputs')
    common.write_json(manifest,identity);source_id=common.digest(identity)
    snapshot=Path(patient['snapshot']);diagnosis=None
    if not snapshot.exists():
        snapshot,diagnosis=recover_diagnosis(task,params,binary,work/'diagnosis-recovery')
        common.write_json(out/'diagnosis_review.json',diagnosis)
        if snapshot is None:
            common.write_json(out/'status.json',dict(task_index=args.task_index,population_id=pop,sample_index=patient['sample_index'],
                complete=False,diagnosis_unresolved=True,passing_control=task['passing_control']))
            print('Diagnosis unresolved:',pop,patient['sample_index'],flush=True);return
    rows=[];failures=[];controls=[]
    for step in STEPS:
        r,f=(storage_runner.run_patient(patient,pop,params,work/f'step{step}',snapshot,binary,task['branches'],source_id,step=step,retain_plots=False) if args.reduced_storage else final.run_patient(patient,pop,params,work/f'step{step}',snapshot,binary,task['branches'],source_id,step=step))
        rows.extend(dict(row,step_seconds=step) for row in r);failures.extend(dict(fail,step_seconds=step) for fail in f)
        if r:
            _,c=final.compare(pd.DataFrame(r))
            if len(c):c['step_seconds']=step;controls.append(c)
        print(f'Task {args.task_index}, pop {pop}, patient {patient["sample_index"]}, step {step}: {len(r)} branches, {len(f)} failures',flush=True)
    frame=pd.DataFrame(rows);frame.to_csv(out/'endpoints.csv',index=False);common.write_json(out/'failures.json',failures)
    comparisons=compare_steps(frame);comparisons.to_csv(out/'step_comparisons.csv',index=False)
    controls=pd.concat(controls,ignore_index=True) if controls else pd.DataFrame();controls.to_csv(out/'self_replay_controls.csv',index=False)
    complete=len(rows)==len(task['branches'])*3 and not failures
    coarse=comparisons[(comparisons.coarse_step==3600)&(comparisons.fine_step==900)] if len(comparisons) else comparisons
    fine=comparisons[(comparisons.coarse_step==1800)&(comparisons.fine_step==900)] if len(comparisons) else comparisons
    status=dict(task_index=args.task_index,population_id=pop,sample_index=patient['sample_index'],passing_control=task['passing_control'],
        diagnosis_recovered=diagnosis is not None,complete=complete,n_failures=len(failures),n_branches=len(rows),
        coarse_converged=complete and bool((coarse.endpoint_relative_error<=.001).all()) and bool((coarse.integrated_cancer_flux_relative_error<=.001).all()),
        fine_converged=complete and bool((fine.endpoint_relative_error<=.001).all()) and bool((fine.integrated_cancer_flux_relative_error<=.001).all()),
        self_controls_pass=controls.empty or bool((controls.maximum_relative_error<=.001).all()))
    common.write_json(out/'status.json',status);print(json.dumps(status),flush=True)


if __name__=='__main__':main()
