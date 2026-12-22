"""Compare conservative primary effects with all completed branch pairs.

The latter retains flagged patients and incomplete designs. It is a numerical
sensitivity, not a replacement primary analysis. Both use finite cancer
percentages with the same one-cell comparison floor.
"""
import argparse
from pathlib import Path
import pandas as pd


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True);rows=[]
    keys=['population_id','day','comparison']
    for q in range(1,7):
        for pop in range(100):
            folder=args.run_root/'results'/f'q{q}'/str(pop);summaries={}
            for label,name in [('primary','paired_effects.csv'),('all_completed_pairs','paired_effects_all_completed.csv')]:
                f=pd.read_csv(folder/name,usecols=[*keys,'sample_index','cancer_cells_change_pct'])
                group=f.groupby(keys).cancer_cells_change_pct.agg(['median','count']).reset_index()
                group=group.rename(columns={'median':label+'_median','count':label+'_n_defined'})
                summaries[label]=group
            paired=summaries['primary'].merge(summaries['all_completed_pairs'],on=keys,how='outer')
            paired['question']=q;paired['median_difference_pp']=paired.all_completed_pairs_median-paired.primary_median
            rows.append(paired)
    frame=pd.concat(rows,ignore_index=True);frame.to_csv(args.output_dir/'numerical_sensitivity_population.csv',index=False)
    output=[]
    for keys,g in frame.groupby(['question','day','comparison']):
        valid=g.dropna(subset=['primary_median','all_completed_pairs_median']);delta=valid.median_difference_pp
        output.append(dict(question=keys[0],day=keys[1],comparison=keys[2],n_populations=len(valid),
            primary_posterior_median=valid.primary_median.median(),sensitivity_posterior_median=valid.all_completed_pairs_median.median(),
            median_abs_population_change_pp=delta.abs().median(),q90_abs_population_change_pp=delta.abs().quantile(.9),
            maximum_abs_population_change_pp=delta.abs().max(),n_changes_over_1pp=int((delta.abs()>1).sum()),
            n_changes_over_5pp=int((delta.abs()>5).sum()),n_sign_flips=int((valid.primary_median*valid.all_completed_pairs_median<0).sum())))
    pd.DataFrame(output).to_csv(args.output_dir/'numerical_sensitivity_summary.csv',index=False)
    print(f'Reviewed {len(rows)} population/question tables',flush=True)


if __name__=='__main__':main()
