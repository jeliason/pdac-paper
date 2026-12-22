"""Quantify nested patient-count stability and summarize final biological contrasts.

Preserves posterior populations as the unit of fit uncertainty. Reports effect
magnitudes, sign changes, rank stability and finite-percentage coverage, without
using stability screens to choose a favorable patient count.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def stability(frame):
    rows=[];changes=[]
    for keys,g in frame.groupby(['question','day','comparison','measure']):
        pivot=g.pivot(index='population_id',columns='nested_patient_target',values='median')
        for a,b in ((20,40),(40,60),(20,60),(60,125),(125,250),(60,250)):
            if a not in pivot or b not in pivot:continue
            p=pivot[[a,b]].dropna();delta=p[b]-p[a]
            for pop,r in p.iterrows():changes.append(dict(question=keys[0],day=keys[1],comparison=keys[2],measure=keys[3],population_id=pop,from_patients=a,to_patients=b,from_median=r[a],to_median=r[b],difference_pp=r[b]-r[a]))
            if p.empty:continue
            rows.append(dict(question=keys[0],day=keys[1],comparison=keys[2],measure=keys[3],from_patients=a,to_patients=b,n_populations=len(p),
                median_abs_change_pp=delta.abs().median(),q90_abs_change_pp=delta.abs().quantile(.9),maximum_abs_change_pp=delta.abs().max(),
                n_changes_over_1pp=int((delta.abs()>1).sum()),n_changes_over_5pp=int((delta.abs()>5).sum()),
                n_sign_flips=int(((p[a]*p[b])<0).sum()),n_sign_flips_both_over_1pct=int(((p[a]*p[b]<0)&(p[a].abs()>1)&(p[b].abs()>1)).sum()),
                from_posterior_median=p[a].median(),to_posterior_median=p[b].median(),
                population_rank_correlation=float(spearmanr(p[a],p[b]).statistic) if p[a].nunique()>1 and p[b].nunique()>1 else np.nan))
    return pd.DataFrame(rows),pd.DataFrame(changes)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--population-summaries',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True);p.add_argument('--target-patients',type=int,choices=(60,125,250),default=60)
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    use=['population_id','question','day','comparison','measure','nested_patient_target','median','n_unique','n_defined','q10','q90','assignment_weighted_median','fraction_decreased']
    frames=[]
    for chunk in pd.read_csv(args.population_summaries,usecols=use,chunksize=50000):
        frames.append(chunk[chunk.measure.isin(['cancer_cells_change_pct','tumor_volume_ml_change_pct','functional_cd8_change_pct','cd8_treg_change_pct','cd8_entry_access_change_pct','cd8_entry_rate_change_pct','central_cd8_change_pct','caf_growth_support_change_pct'])])
    frame=pd.concat(frames,ignore_index=True)
    c=frame[frame.measure=='cancer_cells_change_pct'];report,changes=stability(c)
    report.to_csv(args.output_dir/'patient_count_stability.csv',index=False);changes.to_csv(args.output_dir/'patient_count_population_changes.csv',index=False)
    q60=frame[frame.nested_patient_target==args.target_patients]
    rows=[]
    for keys,g in q60.groupby(['question','day','comparison','measure']):
        valid=g[g['median'].notna()]
        rows.append(dict(zip(('question','day','comparison','measure'),keys))|dict(n_populations=len(valid),median_population_median=valid['median'].median(),
            q05_population_median=valid['median'].quantile(.05),q95_population_median=valid['median'].quantile(.95),
            minimum_population_median=valid['median'].min(),maximum_population_median=valid['median'].max(),
            n_populations_decreased=int((valid['median']<0).sum()),
            n_population_median_reduction_over_5pct=int((valid['median']<-5).sum()),
            n_population_median_reduction_over_20pct=int((valid['median']<-20).sum()),
            median_weighted_population_median=valid.assignment_weighted_median.median(),
            minimum_defined_patients=int(valid.n_defined.min()) if len(valid) else 0,
            total_undefined_patient_percentages=int((g.n_unique-g.n_defined).sum())))
    pd.DataFrame(rows).to_csv(args.output_dir/'biological_contrast_summary.csv',index=False)
    # Matched population mechanism checks, using the same Q6 patient cohort.
    d=c[(c.question==6)&(c.day==90)&(c.nested_patient_target==args.target_patients)]
    names=['original:nivo_vs_original:gvax','kill_replay:nivo_vs_kill_replay:gvax','space_replay:nivo_vs_space_replay:gvax']
    pivot=d[d.comparison.isin(names)].pivot(index='population_id',columns='comparison',values='median').dropna()
    pivot['removed_benefit_fraction']=1-pivot[names[1]]/pivot[names[0]]
    pivot.to_csv(args.output_dir/'matched_population_nivolumab_mechanism.csv')
    # Fractions are descriptive contrasts of population medians, not additive
    # mechanistic shares. Omit near-zero (<1%) original effects from fractions.
    meaningful=pivot[pivot[names[0]]<=-1]
    mechanism=dict(n_populations=len(pivot),n_original_benefit_at_least_1pct=len(meaningful),
        median_original_cancer_change_pct=float(pivot[names[0]].median()),median_killing_replay_cancer_change_pct=float(pivot[names[1]].median()),
        median_space_replay_cancer_change_pct=float(pivot[names[2]].median()),
        median_fraction_of_population_median_benefit_removed=float(meaningful.removed_benefit_fraction.median()),
        interpretation='Within-population matched median contrast. Feedback interactions prevent an additive partition of mechanisms.')
    (args.output_dir/'nivolumab_mechanism_summary.json').write_text(json.dumps(mechanism,indent=2)+'\n')
    print(json.dumps(mechanism,indent=2))


if __name__=='__main__':main()
