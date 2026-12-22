"""Measure smaller output formats on completed patients without deleting data.

Preserves full precision and exact saved sample values. Clinical numerical
records remain in unchanged JSON. Daily curves retain the existing six-hour
samples around treatment days 5–9. Replay references and metadata are tested
with lossless packaging. Original caches and their hash contracts are untouched.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
import numpy as np
import pandas as pd

KEYS=('cancer_cells','tumor_volume_ml','collagen_mass','functional_cd8','progenitor_cd8','terminal_cd8',
      'total_cd8','treg','cd8_treg','mycaf','icaf','apcaf','macrophage_m1','macrophage_m2','caf_growth_support',
      'central_cd8','cd8_entry_rate','cd8_entry_access','cd8_cancer_access','cxcl12_concentration',
      'cd8_kill_rate_per_cancer','pd1_killing_access','antibody_occupancy','effector_basal_growth',
      'effector_vaccine_growth','effector_death','effector_clearance','pex_inflow','reinvigoration',
      'progenitor_differentiation','progenitor_death','progenitor_reflux','terminal_death','new_progenitor_source')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def retained_time_mask(t):
    return np.isclose(t,np.rint(t),atol=1e-9,rtol=0)|((t>=5)&(t<=9))|(t==t[0])|(t==t[-1])


def choose_samples(root,pops):
    output=[]
    for position,pop in enumerate(pops):
        excluded=set()
        for q in range(1,7):
            path=root/'results'/f'q{q}'/str(pop)/'status.json'
            if not path.exists():raise ValueError('all six questions must be finished for sample population')
            excluded.update(json.loads(path.read_text())['excluded_sample_indices'])
        selection=json.loads((root/'patients'/str(pop)/'selection.json').read_text())
        available=[p for p in selection['patients'][60:] if (root/'shared-cache'/str(pop)/str(p['sample_index'])).is_dir()]
        for label,patients in [('clean',[p for p in available if p['sample_index'] not in excluded]),('flagged',[p for p in available if p['sample_index'] in excluded])]:
            if not patients:continue
            patient=patients[min(len(patients)-1,int((position+.5)/len(pops)*len(patients)))]
            output.append(dict(population_id=pop,sample_index=patient['sample_index'],quality=label))
    return output


def prototype(folder,out):
    out.mkdir(parents=True,exist_ok=True);files=[p for p in folder.iterdir() if p.is_file()]
    compacts=sorted(p for p in files if p.name.endswith('.compact.npz'))
    if not compacts:raise ValueError('no compact trajectory files')
    metadata=[p for p in files if p.suffix in ('.json','.log','.xml','.tsv','.txt')]
    dense=[p for p in files if p.name.endswith(('.bin','.bin.gz'))]
    all_arrays={};key_arrays={};source_hashes={};branches=[];reference_bytes=0
    for i,path in enumerate(compacts):
        source_hashes[path.name]=sha(path)
        with np.load(path,allow_pickle=False) as source:
            t=source['time_days'];names=source['names'].tolist();values=source['values']
            mask=retained_time_mask(t);indices=[names.index(k) for k in KEYS if k in names]
            kept_names=[names[j] for j in indices]
            if len(kept_names)!=len(KEYS):raise ValueError('missing requested plotting field')
            all_arrays[f'b{i}_time']=t[mask];all_arrays[f'b{i}_names']=np.array(names);all_arrays[f'b{i}_values']=values[mask]
            key_arrays[f'b{i}_time']=t[mask];key_arrays[f'b{i}_values']=values[mask][:,indices]
            branches.append(path.name.removesuffix('.compact.npz'))
    all_arrays['branches']=np.array(branches);key_arrays['branches']=np.array(branches);key_arrays['names']=np.array(KEYS)
    full=out/'daily_all_fields.npz';small=out/'daily_key_fields.npz'
    np.savez_compressed(full,**all_arrays);np.savez_compressed(small,**key_arrays)
    # Reload and verify the actual written format, including every retained value.
    with np.load(small,allow_pickle=False) as check:
        for key,array in key_arrays.items():
            if not np.array_equal(check[key],array):raise ValueError('reduced plotting values changed')
    archive=out/'numerical_records_and_references.tar.gz'
    with tarfile.open(archive,'w:gz',compresslevel=6) as package:
        for path in metadata:
            source_hashes[path.name]=sha(path);package.add(path,arcname=path.name)
            if path.suffix=='.tsv':reference_bytes+=path.stat().st_size
    # Every endpoint, budget, provenance, log, XML, sidecar and reference is
    # byte-identical after lossless packaging. Nothing was rewritten in place.
    with tarfile.open(archive,'r:gz') as package:
        for member in package:
            if member.isfile():
                data=package.extractfile(member).read()
                if hashlib.sha256(data).hexdigest()!=source_hashes[member.name]:raise ValueError('metadata archive differs')
    result=dict(n_branches=len(compacts),n_fields=len(KEYS),
        original_compact_bytes=sum(p.stat().st_size for p in compacts),
        original_metadata_bytes=sum(p.stat().st_size for p in metadata),
        original_replay_reference_bytes=reference_bytes,
        original_dense_failure_bytes=sum(p.stat().st_size for p in dense),
        original_total_logical_bytes=sum(p.stat().st_size for p in files),
        original_total_allocated_bytes=sum(p.stat().st_blocks*512 for p in files),
        daily_all_fields_bytes=full.stat().st_size,daily_key_fields_bytes=small.stat().st_size,
        lossless_metadata_archive_bytes=archive.stat().st_size,
        proposed_routine_bytes=small.stat().st_size+archive.stat().st_size,
        source_sha256=source_hashes,prototype_sha256={p.name:sha(p) for p in (full,small,archive)})
    (out/'manifest.json').write_text(json.dumps(result,indent=2)+'\n');return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--populations',type=int,nargs='+',default=[0,3,7]);args=p.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    samples=choose_samples(args.run_root,args.populations);rows=[]
    (args.output_dir/'sample_selection.json').write_text(json.dumps(samples,indent=2)+'\n')
    for s in samples:
        folder=args.run_root/'shared-cache'/str(s['population_id'])/str(s['sample_index'])
        result=prototype(folder,args.output_dir/f"pop{s['population_id']}_patient{s['sample_index']}")
        row=dict(s,**{k:v for k,v in result.items() if not isinstance(v,dict)})
        row['routine_reduction_factor']=(row['original_compact_bytes']+row['original_metadata_bytes'])/row['proposed_routine_bytes']
        rows.append(row);print(json.dumps(row),flush=True)
    frame=pd.DataFrame(rows);frame.to_csv(args.output_dir/'storage_measurements.csv',index=False)
    clean=frame[frame.quality=='clean']
    report=dict(n_sample_patients=len(frame),clean_patients=len(clean),
        median_original_routine_MB=float(((clean.original_compact_bytes+clean.original_metadata_bytes)/1e6).median()),
        median_daily_all_fields_MB=float((clean.daily_all_fields_bytes/1e6).median()),
        median_daily_key_fields_MB=float((clean.daily_key_fields_bytes/1e6).median()),
        median_lossless_metadata_MB=float((clean.lossless_metadata_archive_bytes/1e6).median()),
        median_proposed_routine_MB=float((clean.proposed_routine_bytes/1e6).median()),
        median_reduction_factor=float(clean.routine_reduction_factor.median()),
        routine_25000_patient_estimate_GB=float(clean.proposed_routine_bytes.median()*25000/1e9),
        notes=['Prototype only. Original files untouched and queued jobs remain held.',
        'Full-precision daily plotting curves retain six-hour samples on treatment days 5–9.',
        'Existing numerical endpoints, integrals and budget checks are kept byte-identical; they are not recomputed from sparse curves.',
        'Estimate excludes detailed exemplars, flagged dense outputs, diagnosis inputs, global tables and unrelated lab usage.',
        'Live-cache compatibility must be implemented before using a reduced retention tier.'])
    (args.output_dir/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
