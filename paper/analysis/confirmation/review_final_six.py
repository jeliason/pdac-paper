"""Audit completed six-question runs and freeze numerical follow-up selections.

Read-only with respect to the original run. Separates branch failures from
endpoint discrepancies and diagnoses the variable responsible for each flag.
"""
from __future__ import annotations
import argparse
from collections import Counter
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
common=final.common


def categorize(error):
    if 'UNRESOLVED_DIAGNOSIS' in error:return 'unresolved_diagnosis'
    if 'budget residual' in error:return 'budget_residual'
    if 'wrong exact endpoint' in error:return 'early_termination'
    if 'Stale file handle' in error or '[Errno 2]' in error or 'STORAGE_GUARD' in error:return 'filesystem'
    if any(term in error for term in ('trajectory changed','sidecar changed','snapshot changed')):return 'cache_provenance'
    if 'nonpositive progenitor capacity' in error:return 'source_capacity_domain'
    if 'corrector convergence' in error or 'hmin' in error:return 'solver_convergence'
    if 'Timed out' in error or 'timed out' in error:return 'timeout'
    if error.startswith("('") or 'reference' in error:return 'reference_dependency'
    return 'other'


def metric_floor(measure):
    return 1e-12 if measure in ('tumor_volume_ml','collagen_mass','exhausted_fraction','exhausted_fraction_cd8',
        'cd8_treg','cd8_fraction','cxcl12_concentration','cd8_entry_access','vascular_access','cd8_cancer_access') else 1.


def audit(root,out):
    out.mkdir(parents=True,exist_ok=True)
    failures=[];flags=[];coverage=[];review={};source_hashes={}; passing={}
    for pop in range(100):
        selection=json.loads((root/'patients'/str(pop)/'selection.json').read_text())
        passing[pop]={p['sample_index']:p for p in selection['patients']}
        for q in range(1,7):
            folder=root/'results'/f'q{q}'/str(pop)
            status=json.loads((folder/'status.json').read_text());coverage.append(dict(status))
            excluded=set(status['excluded_sample_indices'])
            for index in excluded:
                review.setdefault((pop,index),set()).add(q);passing[pop].pop(index,None)
            paths=[folder/'failures.json',folder/'numerical_controls.csv',folder/'endpoints.csv',folder/'design.json']
            for path in paths:source_hashes[str(path)]=common.shared.sha256(path)
            for fail in json.loads(paths[0].read_text()):failures.append(dict(question=q,category=categorize(fail['error']),**fail))
            controls=pd.read_csv(paths[1]);bad=controls[controls.maximum_relative_error>.001]
            if not len(bad):continue
            frame=pd.read_csv(paths[2]).set_index(['sample_index','case','arm','day'])
            for r in bad.itertuples():
                a=frame.loc[(r.sample_index,r.case,r.arm,r.day)];b=frame.loc[(r.sample_index,'original',r.arm,r.day)]
                errors={m:abs(a[m]-b[m])/max(abs(b[m]),metric_floor(m)) for m in common.MEASURES}
                measure=max(errors,key=errors.get)
                flags.append(dict(question=q,population_id=pop,sample_index=r.sample_index,case=r.case,arm=r.arm,day=r.day,
                    maximum_relative_error=r.maximum_relative_error,worst_measure=measure,control_value=float(a[measure]),reference_value=float(b[measure])))
    pd.DataFrame(coverage).to_csv(out/'coverage.csv',index=False)
    ff=pd.DataFrame(failures);ff.to_csv(out/'failure_inventory.csv',index=False)
    flag_frame=pd.DataFrame(flags);flag_frame.to_csv(out/'control_flag_inventory.csv',index=False)
    if len(ff):ff.drop_duplicates(['population_id','sample_index','case','arm','day','error']).to_csv(out/'unique_branch_failures.csv',index=False)
    if len(flag_frame):flag_frame.drop_duplicates(['population_id','sample_index','case','arm','day']).to_csv(out/'unique_control_flags.csv',index=False)
    selections={pop:json.loads((root/'patients'/str(pop)/'selection.json').read_text()) for pop in range(100)}
    rng=np.random.default_rng(20261207);controls=[]
    for chain in range(4):
        candidates=[(pop,p) for pop,patients in passing.items() if selections[pop]['posterior_draw_location']['chain']==chain for p in patients.values()]
        if not candidates:raise ValueError('no passing control in fitting run')
        pop,patient=candidates[int(rng.integers(len(candidates)))];controls.append((pop,patient['sample_index']))
        review.setdefault((pop,patient['sample_index']),set()).update(range(1,7))
    tasks=[]
    for (pop,index),questions in sorted(review.items()):
        selection=selections[pop];patient=next(p for p in selection['patients'] if p['sample_index']==index)
        cases=sorted(set(branch for q in questions for branch in final.branches(q) if branch[0]!='production_control'),
            key=lambda b:(b[2],b[0]!='original',b[0],b[1]))
        tasks.append(dict(population_id=pop,patient=patient,questions=sorted(questions),branches=cases,
            passing_control=(pop,index) in controls,required_hashes=selection['required_hashes'],theta_sha256=selection['theta_sha256']))
    plan=dict(schema_version=1,seed=20261207,steps_seconds=[3600,1800,900],tasks=tasks,
        scope='All excluded patients plus one fixed-seed passing patient per fitting run. No replacement of patients. Production adaptive failures retained as provenance. Dense steps compared on identical original starts. Missing diagnosis states receive separate source-off dense diagnosis checks.',
        passing_controls=[dict(population_id=p,sample_index=i) for p,i in controls],source_sha256=source_hashes)
    common.write_json(out/'numerical_review_plan.json',plan)
    report=dict(n_question_tasks=len(coverage),excluded_patient_question_slots=sum(c['n_selected']-c['n_primary'] for c in coverage),
        unique_flagged_patients=len(set(review)-set(controls)),n_review_patients=len(tasks),
        failure_categories=dict(Counter(f['category'] for f in failures)),
        unique_failure_categories=dict(Counter(ff.drop_duplicates(['population_id','sample_index','case','arm','day','error']).category)) if len(ff) else {},
        control_flag_cases=dict(Counter(f['case'] for f in flags)),control_flag_variables=dict(Counter(f['worst_measure'] for f in flags)),
        total_review_branches_per_step=sum(len(t['branches']) for t in tasks))
    common.write_json(out/'audit_summary.json',report);print(json.dumps(report,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();audit(args.run_root,args.output_dir)


if __name__=='__main__':main()
