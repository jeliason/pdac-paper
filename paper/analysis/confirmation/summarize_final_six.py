"""Collect final Slurm task status and summarize population-level effects.

Never silently treats missing or failed populations as successful. Posterior
quantiles summarize population medians, not pooled patient rows. A separate
coverage table records missing tasks and each task's numerical exclusions.
"""
import argparse
import json
from pathlib import Path
import pandas as pd


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True)
    args=p.parse_args();coverage=[];frames=[]
    for q in range(1,7):
        for pop in range(100):
            folder=args.run_root/'results'/f'q{q}'/str(pop)
            status=folder/'status.json'
            if not status.exists():coverage.append(dict(question=q,population_id=pop,task_status='missing'));continue
            record=json.loads(status.read_text());record['task_status']='complete' if record['complete'] and record['numerical_controls_pass'] else 'flagged'
            coverage.append(record)
            path=folder/'population_summary.csv'
            if path.exists():
                frame=pd.read_csv(path)
                if len(frame):frame['question']=q;frames.append(frame)
    out=args.run_root/'summary';out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(coverage).to_csv(out/'coverage.csv',index=False)
    all_summaries=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    all_summaries.to_csv(out/'population_summaries.csv',index=False)
    rows=[]
    if len(all_summaries):
        for keys,g in all_summaries.groupby(['question','day','comparison','measure','nested_patient_target']):
            valid=g[g['median'].notna()]
            if valid.empty:continue
            row=dict(zip(('question','day','comparison','measure','nested_patient_target'),keys))
            row.update(n_posterior_draws=len(valid),n_expected_draws=100,
                median_population_median=float(valid['median'].median()),
                q05_population_median=float(valid['median'].quantile(.05)),q95_population_median=float(valid['median'].quantile(.95)),
                fraction_draw_medians_decreased=float((valid['median']<0).mean()),
                median_valid_patients_per_draw=float(valid.n_unique.median()),minimum_valid_patients_per_draw=int(valid.n_unique.min()))
            rows.append(row)
    pd.DataFrame(rows).to_csv(out/'posterior_summary.csv',index=False)
    status=dict(expected_tasks=600,recorded_tasks=sum(r['task_status']!='missing' for r in coverage),
        complete_tasks=sum(r['task_status']=='complete' for r in coverage),flagged_tasks=sum(r['task_status']=='flagged' for r in coverage),
        missing_tasks=sum(r['task_status']=='missing' for r in coverage))
    (out/'status.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status,indent=2))


if __name__=='__main__':main()
