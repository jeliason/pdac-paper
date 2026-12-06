"""Freeze a nested patient expansion in the same posterior populations."""
from __future__ import annotations
import argparse
import copy
import json
from pathlib import Path
import numpy as np
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.baseline_response_analysis import load_analysis_frame


def expand_patients(source,frame,count,seed):
    result=copy.deepcopy(source)
    for pop in result['populations']:
        original=pop['patients'];original_ids=[p['sample_index'] for p in original]
        if len(set(original_ids))!=len(original_ids):raise ValueError('duplicate original patient')
        if count<len(original):raise ValueError('expansion cannot remove patients')
        group=frame[frame.population_id==pop['population_id']]
        counts=group.sample_index.value_counts()
        if not set(original_ids)<=set(counts.index):raise ValueError('original patient not eligible')
        remaining=sorted(set(map(int,counts.index))-set(original_ids))
        if count-len(original)>len(remaining):raise ValueError('too few eligible patients')
        rng=np.random.default_rng(np.random.SeedSequence([seed,pop['population_id'],624]))
        # Keep random order so additional nested prefixes remain random samples.
        extra=rng.choice(remaining,count-len(original),replace=False)
        pop['patients']=original+[dict(sample_index=int(i),assignment_multiplicity=int(counts.loc[i])) for i in extra]
        pop['initial_patient_count']=len(original)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--protocol',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();source=json.loads(args.source.read_text());protocol=json.loads(args.protocol.read_text())
    frame,provenance=load_analysis_frame()
    for key in ('population_selection','draws_per_fitting_run','exclude_population_ids','random_seed'):
        if source['protocol'].get(key)!=protocol.get(key):raise ValueError(f'population selection changed: {key}')
    if provenance['patient_index_sha256']!=source['source_hashes']['patient_index']:raise ValueError('patient mapping changed')
    result=expand_patients(source,frame,int(protocol['patients_per_population']),int(protocol['expansion_seed']))
    result.update(protocol=protocol,protocol_sha256=shared.sha256(args.protocol),parent_selection_sha256=shared.sha256(args.source),expansion_script_sha256=shared.sha256(Path(__file__)))
    output=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if args.output.exists() and args.output.read_text()!=output:raise SystemExit('Existing selection differs. Choose another filename.')
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(output)
    print(args.output)


if __name__=='__main__':main()
