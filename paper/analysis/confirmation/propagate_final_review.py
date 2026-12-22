"""Propagate observed review flags to every question sharing that branch.

Produces an additional conservative sensitivity. It never restores originally
excluded patients or overwrites the frozen primary. Review sample selection
was fixed before convergence outcomes were examined.
"""
import argparse
import json
from pathlib import Path
import pandas as pd
from paper.analysis.confirmation.final_experiments import branches


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--plan',type=Path,required=True);p.add_argument('--review-results',type=Path,required=True)
    p.add_argument('--run-root',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True);plan=json.loads(args.plan.read_text())
    branch_to_questions={}
    for q in range(1,7):
        for case,arm,day in branches(q):branch_to_questions.setdefault((case,arm,day),set()).add(q)
    invalid={};evidence=[];missing=[]
    for i,t in enumerate(plan['tasks']):
        folder=args.review_results/str(i);status=folder/'status.json'
        if not status.exists():missing.append(i);continue
        state=json.loads(status.read_text())
        if state.get('diagnosis_unresolved'):continue
        bad={}
        for f in json.loads((folder/'failures.json').read_text()):
            if all(k in f for k in ('case','arm','day')):bad[(f['case'],f['arm'],int(f['day']))]='review branch failed'
            else:
                for c,a,d in t['branches']:bad[(c,a,int(d))]='patient-level review failure'
        path=folder/'step_comparisons.csv'
        if path.exists():
            try:c=pd.read_csv(path)
            except pd.errors.EmptyDataError:c=pd.DataFrame(columns=['fine_step','endpoint_relative_error','integrated_cancer_flux_relative_error'])
            c=c[(c.fine_step==900)&((c.endpoint_relative_error>.001)|(c.integrated_cancer_flux_relative_error>.001))]
            for r in c.itertuples():bad[(r.case,r.arm,int(r.day))]='step convergence exceeds tolerance'
        path=folder/'self_replay_controls.csv'
        if path.exists():
            try:c=pd.read_csv(path)
            except pd.errors.EmptyDataError:c=pd.DataFrame()
            if len(c):
                for r in c[c.maximum_relative_error>.001].itertuples():bad[(r.case,r.arm,int(r.day))]='self replay exceeds tolerance'
        for branch,reason in bad.items():
            for q in branch_to_questions.get(branch,set()):
                invalid.setdefault((q,t['population_id']),set()).add(t['patient']['sample_index'])
                evidence.append(dict(question=q,population_id=t['population_id'],sample_index=t['patient']['sample_index'],case=branch[0],arm=branch[1],day=branch[2],reason=reason))
    pd.DataFrame(evidence).to_csv(args.output_dir/'propagated_review_flags.csv',index=False)
    rows=[];coverage=[]
    for q in range(1,7):
        for pop in range(100):
            folder=args.run_root/'results'/f'q{q}'/str(pop)
            frame=pd.read_csv(folder/'paired_effects.csv',usecols=['day','comparison','sample_index','cancer_cells_change_pct'])
            excluded=invalid.get((q,pop),set())
            current=json.loads((folder/'status.json').read_text())
            newly_excluded=excluded-set(current['excluded_sample_indices'])
            coverage.append(dict(question=q,population_id=pop,n_primary=current['n_primary'],n_additionally_excluded=len(newly_excluded),n_review_sensitivity=current['n_primary']-len(newly_excluded)))
            for label,f in [('primary',frame),('review_sensitivity',frame[~frame.sample_index.isin(excluded)])]:
                g=f.groupby(['day','comparison']).cancer_cells_change_pct.agg(['median','count']).reset_index()
                g['question']=q;g['population_id']=pop;g['analysis']=label;rows.append(g)
    coverage=pd.DataFrame(coverage);coverage.to_csv(args.output_dir/'propagated_review_coverage.csv',index=False)
    all_rows=pd.concat(rows,ignore_index=True);all_rows.to_csv(args.output_dir/'review_sensitivity_population.csv',index=False)
    pair=all_rows.pivot(index=['question','population_id','day','comparison'],columns='analysis',values='median').reset_index()
    pair['difference_pp']=pair.review_sensitivity-pair.primary
    report=[]
    for keys,g in pair.groupby(['question','day','comparison']):
        g=g.dropna(subset=['primary','review_sensitivity']);d=g.difference_pp.abs()
        report.append(dict(question=keys[0],day=keys[1],comparison=keys[2],n_populations=len(g),primary_posterior_median=g.primary.median(),review_posterior_median=g.review_sensitivity.median(),maximum_population_change_pp=d.max(),n_sign_flips=int((g.primary*g.review_sensitivity<0).sum())))
    pd.DataFrame(report).to_csv(args.output_dir/'review_sensitivity_summary.csv',index=False)
    summary=dict(expected_review_records=len(plan['tasks']),missing_review_records=missing,
        additional_patient_question_exclusions=int(coverage.n_additionally_excluded.sum()),
        additional_exclusions_by_question=coverage.groupby('question').n_additionally_excluded.sum().to_dict())
    (args.output_dir/'review_sensitivity_status.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
