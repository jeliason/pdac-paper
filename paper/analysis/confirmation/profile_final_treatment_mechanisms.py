"""Profile cell abundance versus killing activity in completed original arms."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd


def percent(a,b):
    return 100*(a/b-1) if b>0 else np.nan


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True);rows=[]
    for pop in range(100):
        folder=args.run_root/'results'/'q6'/str(pop)
        status=json.loads((folder/'status.json').read_text());excluded=set(status['excluded_sample_indices'])
        frame=pd.read_csv(folder/'endpoints.csv');frame=frame[(frame.case=='original')&~frame.sample_index.isin(excluded)]
        a=frame[frame.arm=='nivo'].merge(frame[frame.arm=='gvax'],on=['population_id','sample_index','day'],suffixes=('_nivo','_gvax'),validate='one_to_one')
        for r in a.itertuples():
            row=dict(population_id=pop,sample_index=r.sample_index,day=r.day,
                cancer_change_pct=percent(r.cancer_cells_nivo,r.cancer_cells_gvax) if r.cancer_cells_gvax>=1 else np.nan,
                mean_functional_cd8_change_pct=percent(r.integrated_functional_cd8_day0_end_nivo,r.integrated_functional_cd8_day0_end_gvax),
                mean_killing_rate_per_cancer_change_pct=percent(r.integrated_cd8_kill_rate_per_cancer_day0_end_nivo,r.integrated_cd8_kill_rate_per_cancer_day0_end_gvax),
                cumulative_cd8_killing_change_pct=percent(r.cumulative_cd8_killing_nivo,r.cumulative_cd8_killing_gvax),
                mean_antibody_occupancy=r.integrated_antibody_occupancy_day0_end_nivo/r.day)
            rows.append(row)
    f=pd.DataFrame(rows);f.to_csv(args.output_dir/'paired_treatment_mechanisms.csv',index=False)
    # Restrict the simultaneous biological profile to defined cancer effects.
    valid=f.dropna(subset=['cancer_change_pct']);group=valid.groupby(['population_id','day']);med=group.median(numeric_only=True).drop(columns='sample_index')
    med['n_defined_patients']=group.size();med=med.reset_index();med.to_csv(args.output_dir/'population_treatment_mechanisms.csv',index=False)
    day90=med[med.day==90]
    summary=dict(n_populations=len(day90),n_less_cancer_and_lower_mean_functional_cd8=int(((day90.cancer_change_pct<0)&(day90.mean_functional_cd8_change_pct<0)).sum()),
        n_mean_killing_rate_increased=int((day90.mean_killing_rate_per_cancer_change_pct>0).sum()),
        median_mean_functional_cd8_change_pct=day90.mean_functional_cd8_change_pct.median(),
        median_mean_killing_rate_per_cancer_change_pct=day90.mean_killing_rate_per_cancer_change_pct.median(),
        note='Medians of paired patient effects within each population, then summarized across populations. Integrated means span days 0 to endpoint. Concentration/abundance is distinct from activity; no individual cell tracking.')
    (args.output_dir/'treatment_mechanism_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
