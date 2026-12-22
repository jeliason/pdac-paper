"""Collect convergence-review status without hiding unresolved cases."""
import argparse
from pathlib import Path
import json
import pandas as pd
from paper.analysis.confirmation.final_experiments import compare


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--plan',type=Path,required=True);p.add_argument('--results',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();plan=json.loads(args.plan.read_text());rows=[];comparisons=[];diagnoses=[];paired_controls=[]
    for i,task in enumerate(plan['tasks']):
        folder=args.results/str(i);status=folder/'status.json'
        if not status.exists():rows.append(dict(task_index=i,population_id=task['population_id'],sample_index=task['patient']['sample_index'],missing=True));continue
        record=json.loads(status.read_text());rows.append(dict(record,missing=False))
        endpoint_path=folder/'endpoints.csv'
        if task['passing_control'] and endpoint_path.exists():
            endpoints=pd.read_csv(endpoint_path)
            for step,g in endpoints.groupby('step_seconds'):
                effects,_=compare(g)
                if len(effects):
                    effects=effects[['population_id','sample_index','day','comparison','cancer_cells_change_pct']].copy()
                    effects['step_seconds']=step;effects['task_index']=i;paired_controls.append(effects)
        path=folder/'step_comparisons.csv'
        if path.exists():
            try:f=pd.read_csv(path)
            except pd.errors.EmptyDataError:f=pd.DataFrame()
            if len(f):f['task_index']=i;f['population_id']=task['population_id'];f['sample_index']=task['patient']['sample_index'];comparisons.append(f)
        path=folder/'diagnosis_review.json'
        if path.exists():diagnoses.append(dict(task_index=i,population_id=task['population_id'],sample_index=task['patient']['sample_index'],**json.loads(path.read_text())))
    args.output_dir.mkdir(parents=True,exist_ok=True);frame=pd.DataFrame(rows);frame.to_csv(args.output_dir/'patient_review_status.csv',index=False)
    if comparisons:
        all_comparisons=pd.concat(comparisons,ignore_index=True)
        all_comparisons.to_csv(args.output_dir/'branch_step_comparisons.csv',index=False)
        controls={i for i,t in enumerate(plan['tasks']) if t['passing_control']}
        control_checks=all_comparisons[all_comparisons.task_index.isin(controls)].copy()
        control_checks['branch_class']=control_checks['case'].map(lambda c:'structural_supply' if c.startswith('cap') else 'original_treatment' if c=='original' else 'mechanism_test')
        groups=[]
        for keys,g in control_checks.groupby(['task_index','population_id','sample_index','branch_class','coarse_step','fine_step']):
            groups.append(dict(zip(('task_index','population_id','sample_index','branch_class','coarse_step','fine_step'),keys))|dict(
                n_compared=len(g),maximum_endpoint_relative_error=g.endpoint_relative_error.max(),maximum_integrated_flux_relative_error=g.integrated_cancer_flux_relative_error.max(),
                n_over_tolerance=int(((g.endpoint_relative_error>.001)|(g.integrated_cancer_flux_relative_error>.001)).sum())))
        pd.DataFrame(groups).to_csv(args.output_dir/'passing_control_branch_checks.csv',index=False)
    if paired_controls:
        pairs=pd.concat(paired_controls,ignore_index=True)
        pairs.to_csv(args.output_dir/'passing_control_effects_by_step.csv',index=False)
        pivot=pairs.pivot(index=['task_index','population_id','sample_index','day','comparison'],columns='step_seconds',values='cancer_cells_change_pct')
        changes=[]
        for a,b in ((3600,900),(1800,900)):
            if a in pivot and b in pivot:
                p=pivot[[a,b]].dropna().reset_index();p['coarse_step']=a;p['fine_step']=b;p['coarse_effect_pct']=p[a];p['fine_effect_pct']=p[b];p['effect_change_pp']=p[b]-p[a];changes.append(p.drop(columns=[a,b]))
        if changes:pd.concat(changes,ignore_index=True).to_csv(args.output_dir/'passing_control_paired_effect_changes.csv',index=False)
    (args.output_dir/'diagnosis_reviews.json').write_text(json.dumps(diagnoses,indent=2)+'\n')
    report=dict(expected_patients=len(plan['tasks']),review_records=int((~frame.missing).sum()),missing_records=int(frame.missing.sum()),
        complete_patients=int(frame.get('complete',pd.Series(False,index=frame.index)).fillna(False).sum()),
        coarse_converged=int(frame.get('coarse_converged',pd.Series(False,index=frame.index)).fillna(False).sum()),
        fine_converged=int(frame.get('fine_converged',pd.Series(False,index=frame.index)).fillna(False).sum()),
        validated_fine_with_self_controls=int((frame.get('fine_converged',pd.Series(False,index=frame.index)).fillna(False)&frame.get('self_controls_pass',pd.Series(False,index=frame.index)).fillna(False)).sum()),
        diagnosis_recovered=sum(d['converged'] for d in diagnoses),diagnosis_unresolved=sum(not d['converged'] for d in diagnoses),
        passing_control_status=[{k:None if pd.isna(v) else v for k,v in r.items()} for r in frame[frame.get('passing_control',pd.Series(False,index=frame.index)).fillna(False)].to_dict('records')])
    (args.output_dir/'status.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':main()
