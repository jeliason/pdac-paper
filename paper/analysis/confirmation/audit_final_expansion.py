"""Read-only provenance, pairing and summary audit of the frozen 250-slot run."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.confirmation.run_final_expansion import scientific_source_id


def check_pair_math(effects,endpoints):
    parts=effects.comparison.str.extract(r'^([^:]+):(.+)_vs_([^:]+):(.+)$')
    if parts.isna().any().any():raise ValueError('unrecognized paired comparison')
    pairs=effects[['sample_index','day','cancer_cells_change_pct','cancer_cells_difference']].copy()
    pairs[['case','arm','base_case','base_arm']]=parts.to_numpy()
    source=endpoints[['sample_index','day','case','arm','cancer_cells']]
    pairs=pairs.merge(source,on=['sample_index','day','case','arm'],validate='many_to_one')
    baseline=source.rename(columns={'case':'base_case','arm':'base_arm','cancer_cells':'baseline'})
    pairs=pairs.merge(baseline,on=['sample_index','day','base_case','base_arm'],validate='many_to_one')
    if len(pairs)!=len(effects):raise ValueError('missing paired branch')
    difference=pairs.cancer_cells-pairs.baseline
    percentage=np.where(pairs.baseline>=1,100*(pairs.cancer_cells/pairs.baseline-1),np.nan)
    scale=np.maximum(np.maximum(pairs.cancer_cells.abs(),pairs.baseline.abs()),1.)
    roundtrip=32*np.finfo(float).eps*scale
    if not (np.abs(difference-pairs.cancer_cells_difference)<=np.maximum(1e-8,roundtrip)+1e-10*pairs.cancer_cells_difference.abs()).all():raise ValueError('paired cancer difference differs')
    if not np.allclose(percentage,pairs.cancer_cells_change_pct,rtol=1e-9,atol=1e-8,equal_nan=True):raise ValueError('paired cancer percentage or subcell flag differs')
    return int(pairs.cancer_cells_change_pct.isna().sum())


def audit(root,catalog_path,out):
    out.mkdir(parents=True,exist_ok=True);catalog=json.loads(catalog_path.read_text());records=[];errors=[];posterior_rows=[]
    if scientific_source_id()!=catalog['scientific_source_id']:raise ValueError('frozen scientific source changed')
    for pop in range(100):
        selection_path=root/f'patients/{pop}/selection.json';selection=json.loads(selection_path.read_text())
        if len(selection['patients'])!=250:raise ValueError('selection does not preserve 250 slots')
        if [p['patient_order'] for p in selection['patients']]!=list(range(250)):raise ValueError('nested slot order changed')
        if len({p['sample_index'] for p in selection['patients']})!=250:raise ValueError('duplicate patient selection')
        if final.shared.sha256(selection_path.parent/'theta.csv')!=selection['theta_sha256']:raise ValueError('selected parameter table changed')
        ids={p['sample_index'] for p in selection['patients']};old_ids={p['sample_index'] for p in selection['patients'][:60]}
        for q in range(1,7):
            folder=root/f'results/q{q}/{pop}';context=dict(question=q,population_id=pop)
            try:
                status=json.loads((folder/'status.json').read_text());design=json.loads((folder/'design.json').read_text())
                if not status['execution_finished'] or status['n_selected']!=250:raise ValueError('unfinished task or changed slot target')
                if design['scientific_source_id']!=catalog['scientific_source_id']:raise ValueError('task scientific identity differs')
                if design['selection_sha256']!=final.shared.sha256(selection_path):raise ValueError('task selection hash differs')
                endpoints=pd.read_csv(folder/'endpoints.csv')
                if endpoints.duplicated(['sample_index','case','arm','day']).any():raise ValueError('duplicate native branch')
                if not set(endpoints.sample_index)<=ids:raise ValueError('unexpected patient in endpoints')
                if not np.isfinite(endpoints.select_dtypes(include='number').to_numpy()).all():raise ValueError('nonfinite endpoint or integral')
                if not (endpoints.endpoint_day==endpoints.day).all():raise ValueError('wrong exact endpoint')
                if (endpoints.groupby('sample_index').initial_species_sha256.nunique()>1).any():raise ValueError('initial state differs across branches')
                parent=Path(catalog['parent_run'])/f'results/q{q}/{pop}/endpoints.csv'
                if final.shared.sha256(parent)!=catalog['parent_endpoint_sha256'][f'{q}:{pop}']:raise ValueError('parent endpoint archive changed')
                original=pd.read_csv(parent);keys=['sample_index','case','arm','day']
                retained=endpoints[endpoints.sample_index.isin(old_ids)].set_index(keys).sort_index();original=original.set_index(keys).sort_index()
                if not retained.index.equals(original.index):raise ValueError('original 60 branch coverage changed')
                for column in original:
                    if pd.api.types.is_numeric_dtype(original[column]):
                        if not np.allclose(retained[column],original[column],rtol=1e-12,atol=1e-12,equal_nan=True):raise ValueError(f'original 60 values changed: {column}')
                    elif not retained[column].equals(original[column]):raise ValueError(f'original 60 provenance changed: {column}')
                excluded=set(status['excluded_sample_indices']);primary=pd.read_csv(folder/'paired_effects.csv',usecols=['sample_index','day','comparison','cancer_cells_change_pct','cancer_cells_difference'])
                if set(primary.sample_index)&excluded:raise ValueError('excluded patient entered primary effects')
                counts=endpoints.groupby('sample_index').size();valid=set(counts[counts==len(final.branches(q))].index)-excluded
                if len(valid)!=status['n_primary']:raise ValueError('primary patient count differs from branch coverage')
                if set(primary.sample_index)!=valid:raise ValueError('primary pairing omits a valid patient')
                undefined=check_pair_math(primary,endpoints)
                summaries=pd.read_csv(folder/'population_summary.csv');saved=summaries[(summaries.nested_patient_target==250)&(summaries.measure=='cancer_cells_change_pct')].set_index(['day','comparison'])['median']
                calculated=primary.groupby(['day','comparison']).cancer_cells_change_pct.median().reindex(saved.index)
                if not np.allclose(saved,calculated,rtol=1e-10,atol=1e-8,equal_nan=True):raise ValueError('250-patient summary does not match paired effects')
                failures=json.loads((folder/'failures.json').read_text());execution=[f for f in failures if any(t in f['error'] for t in ('STORAGE_GUARD','[Errno 2]','Stale file handle','trajectory changed','sidecar changed'))]
                original_failures=json.loads((parent.parent/'failures.json').read_text())
                new_execution=[f for f in execution if f not in original_failures]
                if new_execution:raise ValueError(f'{len(new_execution)} unresolved new storage/cache errors in scientific failure list')
                for (day,comparison),median in calculated.items():posterior_rows.append(dict(context,day=day,comparison=comparison,median=median))
                records.append(dict(context,n_selected=250,n_primary=len(valid),n_endpoints=len(endpoints),n_preserved_original_execution_flags=len(execution),n_primary_pair_rows=len(primary),undefined_cancer_percentages=undefined,parent_rows_unchanged=True,pair_math_pass=True,summary_pass=True))
            except Exception as exc:errors.append(dict(context,error=str(exc)))
        print(f'Audited population {pop}',flush=True)
    pd.DataFrame(records).to_csv(out/'consistency_coverage.csv',index=False)
    if not errors:
        direct=pd.DataFrame(posterior_rows).groupby(['question','day','comparison'])['median'].median()
        global_summary=pd.read_csv(root/'summary/posterior_summary.csv')
        global_summary=global_summary[(global_summary.nested_patient_target==250)&(global_summary.measure=='cancer_cells_change_pct')].set_index(['question','day','comparison'])['median_population_median']
        if not direct.index.equals(global_summary.sort_index().index) or not np.allclose(direct,global_summary.reindex(direct.index),rtol=1e-10,atol=1e-8,equal_nan=True):errors.append(dict(error='global posterior summary differs from audited patient effects'))
    result=dict(expected_tasks=600,passed_tasks=len(records),failed_tasks=len(errors),scientific_source_id=catalog['scientific_source_id'],errors=errors)
    (out/'consistency_status.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    if errors:raise RuntimeError('consistency audit found unresolved discrepancies')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--parent-catalog',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args();audit(args.run_root,args.parent_catalog,args.output_dir)


if __name__=='__main__':main()
