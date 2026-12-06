"""Freeze outcome-independent confirmation selections from released artifacts."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.baseline_response_analysis import load_analysis_frame
from paper.analysis.native import run_pex_counterfactuals as shared
ROOT=shared.ROOT


def select_populations(frame,quantiles,excluded=()):
    unique=frame.drop_duplicates(['population_id','sample_index'])
    med=unique.groupby('population_id')['baseline__progenitor_exhausted_fraction_of_cd8'].median().sort_index()
    available=med.drop(list(excluded),errors='ignore');selected=[]
    for q in quantiles:
        if not 0<=q<=1:raise ValueError('population quantiles must lie in [0,1]')
        target=float(med.quantile(q))
        candidates=[int(i) for i in available.index if i not in selected]
        if not candidates:raise ValueError('too few distinct candidate populations')
        chosen=min(candidates,key=lambda i:(abs(float(available.loc[i])-target),i))
        selected.append(chosen)
    return selected,med


def posterior_population_ids(frame, protocol, locations):
    eligible=set(map(int,frame.population_id.unique()))-set(protocol.get('exclude_population_ids',()))
    selected=[]
    for chain in sorted({loc['chain'] for loc in locations}):
        candidates=sorted(i for i,loc in enumerate(locations) if loc['chain']==chain and i in eligible)
        n=int(protocol['draws_per_fitting_run'])
        if n<1 or n>len(candidates):raise ValueError('insufficient posterior draws in fitting run')
        rng=np.random.default_rng(np.random.SeedSequence([int(protocol['random_seed']),int(chain),812]))
        selected.extend(sorted(map(int,rng.choice(candidates,n,replace=False))))
    return selected


def make_selection(frame,protocol,locations=None):
    if protocol.get('population_selection')=='posterior_random_by_fitting_run':
        if locations is None:raise ValueError('posterior draw locations required')
        ids=posterior_population_ids(frame,protocol,locations)
        med=frame.drop_duplicates(['population_id','sample_index']).groupby('population_id')['baseline__progenitor_exhausted_fraction_of_cd8'].median()
        quantiles=[None]*len(ids)
    else:
        ids,med=select_populations(frame,protocol['population_quantiles'],protocol.get('exclude_population_ids',()))
        quantiles=protocol['population_quantiles']
    n=int(protocol['patients_per_population']);seed=int(protocol['random_seed'])
    if n<1:raise ValueError('positive patient count required')
    populations=[]
    for pop,q in zip(ids,quantiles):
        group=frame[frame.population_id==pop];counts=group.sample_index.value_counts()
        candidates=np.sort(group.sample_index.unique())
        if n>len(candidates):raise ValueError(f'population {pop} has only {len(candidates)} eligible unique patients')
        rng=np.random.default_rng(np.random.SeedSequence([seed,pop]))
        selected=np.sort(rng.choice(candidates,n,replace=False))
        populations.append(dict(population_id=int(pop),target_quantile=q,baseline_progenitor_median=float(med.loc[pop]),
          n_eligible_unique=len(candidates),patients=[dict(sample_index=int(i),assignment_multiplicity=int(counts.loc[i])) for i in selected]))
    return populations,med


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',type=Path,default=ROOT/'paper/analysis/confirmation/protocols/protocol_posterior_v2.json')
    parser.add_argument('--output',type=Path,default=ROOT/'paper/analysis/confirmation/selections/selection_posterior_v2.json')
    args=parser.parse_args();protocol=json.loads(args.protocol.read_text())
    frame,provenance=load_analysis_frame()
    meta_path=ROOT/'artifacts/exact_treatment_pool/pool_meta.json'
    locations=json.loads(meta_path.read_text())['posterior_draw_locations']
    populations,med=make_selection(frame,protocol,locations)
    for population in populations:population['posterior_draw_location']=locations[population['population_id']]
    pilot=json.loads((ROOT/'paper/analysis/treatment_followup_summary.json').read_text())['protocol']
    required={'theta':pilot['theta_sha256'],'binary':pilot['binary_sha256'],'template':pilot['template_sha256'],
      'healthy':pilot['healthy_sha256'],'drugs':pilot['drugs_sha256'],'model_rhs':pilot['model_rhs_sha256']}
    selection=dict(schema_version=1,protocol=protocol,protocol_sha256=shared.sha256(args.protocol),
      selector_sha256=shared.sha256(Path(__file__)),populations=populations,required_hashes=required,
      source_hashes={'patient_index':provenance['patient_index_sha256'],'reduction_summary':provenance['reduction_summary_sha256'],
        'pool_meta':shared.sha256(meta_path),
        'baseline':shared.sha256(ROOT/'artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet')})
    output=json.dumps(selection,indent=2,allow_nan=False)+'\n'
    if args.output.exists() and args.output.read_text()!=output:raise SystemExit('Selection already exists and differs. Use a new output filename to version a changed protocol.')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(output)
    med.rename('baseline_progenitor_fraction').to_csv(args.output.with_name(args.output.stem+'_population_ranking.csv'))
    print(json.dumps({'selection':str(args.output),'populations':[{k:p[k] for k in ('population_id','target_quantile','baseline_progenitor_median')} for p in populations],
      'n_patients':sum(len(p['patients']) for p in populations)},indent=2))


if __name__=='__main__':main()
