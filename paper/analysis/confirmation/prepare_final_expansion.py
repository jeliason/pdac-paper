"""Freeze population identities and prepare nested 60/125/250 patient sets.

The recovered full population parameters are frozen on the original platform
and verified against released patient vectors. New independent candidates use
the canonical Bayes-VPop NumPy eligibility function without copying its math.
Clinical diagnosis rejects do not occupy patient slots. Numerical failures do
occupy frozen slots, remain explicit and are not replaced.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
from paper.analysis.confirmation import final_experiments as final
from paper.analysis.confirmation.prepare_final_patients import prepare_one

common,shared=final.common,final.shared
SEED=20261208


def recover_saved_population(natural,residuals,logit):
    """Recover the original affine latent map with held-out-vector checks."""
    latent=np.log(natural)
    latent[:,logit]=np.log(natural[:,logit])-np.log1p(-natural[:,logit])
    fit=np.arange(len(natural))%5!=0
    x=residuals[fit];y=latent[fit]
    xc=x-x.mean(axis=0);yc=y-y.mean(axis=0)
    scale=(xc*yc).sum(axis=0)/(xc*xc).sum(axis=0)
    if not np.isfinite(scale).all() or (scale<=0).any():raise ValueError('released vectors do not identify positive patient scales')
    mu=y.mean(axis=0)-scale*x.mean(axis=0)
    from scripts.build_exact_treatment_pool import natural_parameters
    reconstructed=natural_parameters(mu+residuals*scale,logit)
    held_error=float(np.max(abs(reconstructed[~fit]-natural[~fit])/np.maximum(abs(natural[~fit]),1e-30)))
    all_error=float(np.max(abs(reconstructed-natural)/np.maximum(abs(natural),1e-30)))
    if max(held_error,all_error)>1e-9:raise ValueError('released population affine reconstruction failed')
    return mu,np.log(scale),held_error,all_error


def freeze_population_parameters(out,old_inputs,bayes_root):
    from paper.figures import build_posterior_results as results
    from scripts.build_exact_treatment_pool import natural_parameters,RECOVERY_SEED,PATIENT_SEED
    out.mkdir(parents=True,exist_ok=True)
    if (out/'population_parameters.npz').exists():raise ValueError('population freeze already exists')
    hashes=results.require_inputs(bayes_root);post=results.import_bayes_vpop_paper(bayes_root)
    draws,locations=results.posterior_draws(post,25)
    old_plan=json.loads((old_inputs/'patient_plan.json').read_text())
    if locations!=[p['posterior_draw_location'] for p in old_plan['populations']]:raise ValueError('posterior population identities changed')
    original_theta=pd.read_csv(shared.ROOT/'artifacts/exact_treatment_pool/theta.csv').set_index('sample_index')
    mapping=pd.read_csv(shared.ROOT/'artifacts/exact_treatment_pool/patient_index.csv').drop_duplicates('sample_index').set_index('sample_index')
    with np.load(shared.ROOT/'artifacts/prior.npz') as prior:logit=prior['logit'].astype(bool)
    residuals=post.patient_residuals(seed=PATIENT_SEED);rng=np.random.default_rng(RECOVERY_SEED)
    means=[];omegas=[];proof=[]
    for pop,draw in enumerate(draws):
        z_mu,z_w=post.recover(*draw,rng);mu,log_omega=post.parameters_from_z(z_mu,z_w)
        canonical_mu=mu.copy();canonical_log_omega=log_omega.copy()
        rows=mapping[mapping.population_id==pop]
        natural=original_theta.loc[rows.index,post.PARAM_NAMES].to_numpy(float)
        population_residuals=residuals[rows.candidate_index.to_numpy(dtype=int)]
        mu,log_omega,held_error,all_error=recover_saved_population(natural,population_residuals,logit)
        means.append(mu.copy());omegas.append(log_omega.copy())
        patient=next(p for p in old_plan['populations'][pop]['patients'] if p['origin']=='released_baseline_valid')
        index=patient['sample_index'];candidate=int(mapping.loc[index,'candidate_index'])
        expected=natural_parameters((mu+np.exp(log_omega)*residuals[candidate])[None,:],logit)[0]
        actual=original_theta.loc[index,post.PARAM_NAMES].to_numpy(float)
        error=float(np.max(abs(expected-actual)/np.maximum(abs(actual),1e-30)))
        if error>1e-9:raise ValueError(f'population {pop} reconstruction differs: {error}')
        canonical=natural_parameters((canonical_mu+np.exp(canonical_log_omega)*residuals[candidate])[None,:],logit)[0]
        canonical_error=float(np.max(abs(canonical-actual)/np.maximum(abs(actual),1e-30)))
        if canonical_error>1e-3:raise ValueError('canonical population identity check failed')
        proof.append(dict(population_id=pop,sample_index=index,candidate_index=candidate,maximum_parameter_relative_error=error,held_out_relative_error=held_error,all_released_vector_relative_error=all_error,canonical_reconstruction_relative_error=canonical_error))
        if (pop+1)%10==0:print(f'Verified recovered population {pop+1}/100',flush=True)
    np.savez_compressed(out/'population_parameters.npz',mu=np.array(means),log_omega=np.array(omegas),L_R=post.L_R,logit=logit,names=np.array(post.PARAM_NAMES))
    # Frozen source copy is private input provenance, not a fork in public code.
    reconstruction=out/'canonical_reconstruction';(reconstruction/'tools').mkdir(parents=True,exist_ok=True);(reconstruction/'data').mkdir(exist_ok=True)
    for source,target in [(bayes_root/'tools/pdac_numpy.py',reconstruction/'tools/pdac_numpy.py'),(bayes_root/'calibration_data.py',reconstruction/'calibration_data.py'),(bayes_root/'data/calibration_targets.csv',reconstruction/'data/calibration_targets.csv')]:shutil.copyfile(source,target)
    common.write_json(out/'population_freeze.json',dict(seed=SEED,n_populations=100,old_patient_plan_sha256=shared.sha256(old_inputs/'patient_plan.json'),
        old_theta_sha256=shared.sha256(old_inputs/'theta.csv'),population_parameters_sha256=shared.sha256(out/'population_parameters.npz'),
        canonical_source_sha256=shared.sha256(reconstruction/'tools/pdac_numpy.py'),calibration_loader_sha256=shared.sha256(reconstruction/'calibration_data.py'),
        calibration_table_sha256=shared.sha256(reconstruction/'data/calibration_targets.csv'),posterior_artifact_sha256=hashes,
        population_parameter_recovery='Recover the original mu and exp(log_omega) algebraically from released latent parameter vectors and their known residuals. Check every fifth vector held out, every released vector, and canonical posterior reconstruction. No outcomes used.',
        recovery_seed=RECOVERY_SEED,posterior_draw_locations=locations,reconstruction_proof=proof,
        patient_selection='Retain original 60 slots. Append 190 independently sampled, eligibility-weighted candidates in fixed proposal order. Prefix 125 is original 60 plus first 65 new slots. Diagnosis eligibility is screened before slot assignment. Numerical failures retain slots.'))
    print('Population freeze complete',flush=True)


def collect_parent(root,out):
    selections=[];designs={};carry={};endpoints={};failures={}
    flags=pd.read_csv(root.parent.parent/'reports/final-six-review-sensitivity-v1/propagated_review_flags.csv')
    for pop in range(100):
        selections.append(json.loads((root/'patients'/str(pop)/'selection.json').read_text()))
        for q in range(1,7):
            folder=root/'results'/f'q{q}'/str(pop);key=f'{q}:{pop}'
            d=json.loads((folder/'design.json').read_text());designs[key]=d['source_id']
            status=json.loads((folder/'status.json').read_text());excluded=set(status['excluded_sample_indices'])
            excluded.update(map(int,flags[(flags.question==q)&(flags.population_id==pop)].sample_index))
            carry[key]=sorted(excluded);endpoints[key]=shared.sha256(folder/'endpoints.csv');failures[key]=shared.sha256(folder/'failures.json')
    if len(set(designs.values()))!=1:raise ValueError('parent scientific source identities disagree')
    example=json.loads((root/'results/q1/0/design.json').read_text())
    common.write_json(out,dict(parent_run=str(root.resolve()),populations=selections,scientific_source_id=next(iter(designs.values())),
        carry_exclusions=carry,parent_endpoint_sha256=endpoints,parent_failure_sha256=failures,
        diagnostic_binary_sha256=example['binary_sha256'],production_binary_sha256=example['production_binary_sha256']))
    print('Collected 100 parent populations and reviewed exclusions',flush=True)


def eligibility_module(inputs):
    import importlib.util,sys
    root=inputs/'canonical_reconstruction';meta=json.loads((inputs/'population_freeze.json').read_text())
    if shared.sha256(root/'tools/pdac_numpy.py')!=meta['canonical_source_sha256']:raise ValueError('canonical eligibility code changed')
    if shared.sha256(root/'calibration_data.py')!=meta['calibration_loader_sha256']:raise ValueError('calibration loader changed')
    artifact_link=root/'artifacts'
    target_artifacts=inputs/'eligibility_artifacts'
    if artifact_link.is_symlink() and artifact_link.resolve()!=target_artifacts.resolve():artifact_link.unlink()
    if not artifact_link.exists():
        try:artifact_link.symlink_to(target_artifacts.resolve(),target_is_directory=True)
        except FileExistsError:pass
    if artifact_link.resolve()!=target_artifacts.resolve():raise ValueError('reconstruction artifact link changed')
    sys.path.insert(0,str(root))
    spec=importlib.util.spec_from_file_location('pdac_expansion_canonical',root/'tools/pdac_numpy.py');post=importlib.util.module_from_spec(spec);spec.loader.exec_module(post)
    return post


def canonical_candidate_rows(candidates,names):
    """Match the exact CSV parser that the frozen simulator wrapper uses."""
    text=pd.DataFrame(candidates,columns=['sample_index',*names]).to_csv(index=False,float_format='%.17g')
    parsed=pd.read_csv(io.StringIO(text)).set_index('sample_index')
    lines=text.splitlines(keepends=True)
    return parsed,{int(row['sample_index']):line for row,line in zip(candidates,lines[1:])}


def diagnose_candidate(patient,params,folder):
    """Persist each eligibility/selection decision for deterministic resume."""
    decision=folder/'candidate_decision.json'
    xml_sha=hashlib.sha256(shared.ParamXMLRenderer(shared.TEMPLATE).render(params)).hexdigest()
    if decision.exists():
        record=json.loads(decision.read_text())
        if record['xml_sha256']!=xml_sha:raise ValueError('candidate parameter binding changed')
        result=record['prepared']
        if record['eligible'] is True and shared.sha256(Path(result['snapshot']))!=result['snapshot_sha256']:raise ValueError('candidate state changed')
        return record
    try:
        prepared=prepare_one(patient,params,folder);eligible=True;error=None
    except Exception as exc:
        error=str(exc)
        eligible=False if any(code in error for code in ('EVOLVE_TOO_SLOW','EVOLVE_TOO_FAST','EVOLVE_DEGENERATE')) else None
        prepared=dict(patient,snapshot=str((folder/'UNRESOLVED_DIAGNOSIS.qsth').resolve()),preparation_error=error,diagnosis_status='ineligible' if eligible is False else 'unresolved')
    record=dict(xml_sha256=xml_sha,prepared=prepared,eligible=eligible,error=error)
    common.write_json(decision,record);return record


def prepare_population(inputs,parent_catalog,old_inputs,out,pop,workers=4,limit_additions=190):
    from scripts.build_exact_treatment_pool import natural_parameters
    out.mkdir(parents=True,exist_ok=True)
    if (out/'selection.json').exists():
        s=json.loads((out/'selection.json').read_text())
        if s['expansion_inputs_sha256']!=shared.sha256(inputs/'population_freeze.json') or s['parent_catalog_sha256']!=shared.sha256(parent_catalog) or s['theta_sha256']!=shared.sha256(out/'theta.csv'):raise ValueError('existing expansion selection differs')
        print(f'Population {pop}: selection already prepared',flush=True);return
    meta=json.loads((inputs/'population_freeze.json').read_text());catalog=json.loads(parent_catalog.read_text());old=catalog['populations'][pop]
    if shared.sha256(old_inputs/'theta.csv')!=meta['old_theta_sha256']:raise ValueError('original theta changed')
    if shared.sha256(inputs/'population_parameters.npz')!=meta['population_parameters_sha256']:raise ValueError('population parameters changed')
    if shared.sha256(shared.BINARY)!=catalog['production_binary_sha256']:raise ValueError('production binary changed')
    common.preflight(old,allow_rebuilt=True)
    with np.load(inputs/'population_parameters.npz') as data:
        mu=data['mu'][pop];omega=np.exp(data['log_omega'][pop]);correlation=data['L_R'];logit=data['logit'];names=data['names'].tolist()
    post=eligibility_module(inputs)
    old_theta=pd.read_csv(old_inputs/'theta.csv').set_index('sample_index')
    selected=[dict(p) for p in old['patients']]
    if len(selected)!=60 or [p['patient_order'] for p in selected]!=list(range(60)):raise ValueError('original nesting changed')
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    parent_root=Path(catalog['parent_run'])
    for patient in selected:
        xml=parent_root/'patients'/str(pop)/'states'/str(patient['sample_index'])/'original.xml'
        if hashlib.sha256(renderer.render(old_theta.loc[patient['sample_index']].to_dict())).hexdigest()!=shared.sha256(xml):raise ValueError('retained patient XML changed')
    residual_rng=np.random.default_rng(np.random.SeedSequence([SEED,pop,302]));accept_rng=np.random.default_rng(np.random.SeedSequence([SEED,pop,303]))
    attempts=[];row_text={};proposal=0;target=60+limit_additions
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while len(selected)<target:
            if proposal>=200000:raise RuntimeError('prespecified proposal limit reached')
            latent=mu+omega*(residual_rng.normal(size=(1024,len(names)))@correlation.T)
            probabilities=post.eligibility_probability(latent);accepted=np.flatnonzero(accept_rng.random(1024)<probabilities)
            values=natural_parameters(latent[accepted],logit);candidates=[]
            for offset,theta in zip(accepted,values):
                index=50_000_000+pop*1_000_000+proposal+int(offset)
                candidates.append(dict(sample_index=index,**dict(zip(names,theta))))
            parsed,text=canonical_candidate_rows(candidates,names)
            for start in range(0,len(candidates),workers):
                if len(selected)>=target:break
                window=candidates[start:start+min(workers,target-len(selected))]
                patients=[dict(sample_index=c['sample_index'],assignment_multiplicity=1,origin='fresh_posterior_eligibility_rejection',candidate_index=c['sample_index']-50_000_000-pop*1_000_000) for c in window]
                futures=[pool.submit(diagnose_candidate,p,parsed.loc[p['sample_index']].to_dict(),out/'states'/str(p['sample_index'])) for p in patients]
                for patient,future in zip(patients,futures):
                    decision=future.result();prepared=decision['prepared'];eligible=decision['eligible'];error=decision['error']
                    if eligible is False:
                        attempts.append(dict(patient,selected=False,diagnosis_eligible=False,error=error));continue
                    prepared['patient_order']=len(selected);selected.append(prepared);row_text[patient['sample_index']]=text[patient['sample_index']]
                    attempts.append(dict(patient,selected=True,patient_order=prepared['patient_order'],diagnosis_eligible=eligible,error=error))
                if len(selected)%20<workers or len(selected)>=target:common.write_json(out/'attempts.json',attempts)
            proposal+=1024
            print(f'Population {pop}: {len(selected)}/{target} slots, {len(attempts)} exact diagnosis checks',flush=True)
    common.write_json(out/'attempts.json',attempts)
    retained={p['sample_index'] for p in old['patients']}
    old_lines=(old_inputs/'theta.csv').read_text().splitlines(keepends=True);header=old_lines[0]
    if next(csv.reader([header]))!=['sample_index',*names]:raise ValueError('parameter order changed')
    preserved=[line for line in old_lines[1:] if int(line.split(',',1)[0]) in retained]
    if len(preserved)!=60:raise ValueError('missing retained parameter rows')
    theta_path=out/'theta.csv';theta_path.write_text(header+''.join(preserved)+''.join(row_text[p['sample_index']] for p in selected[60:]))
    # Verify selected state bindings against the final file read by treatment jobs.
    check=pd.read_csv(theta_path).set_index('sample_index')
    for patient in selected:
        params=check.loc[patient['sample_index']].to_dict();snapshot=Path(patient['snapshot'])
        if snapshot.exists() and shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(hashlib.sha256(renderer.render(params)).hexdigest()):raise ValueError('final CSV changed diagnosis binding')
    selection=dict(schema_version=2,population_id=pop,posterior_draw_location=old['posterior_draw_location'],patients=selected,
        theta_sha256=shared.sha256(theta_path),required_hashes=old['required_hashes'],protocol={'days':[21,90],'nested_sizes':[20,40,60,125,250]},
        production_binary_sha256=catalog['production_binary_sha256'],expansion_inputs_sha256=shared.sha256(inputs/'population_freeze.json'),
        parent_selection_sha256=shared.sha256(parent_root/'patients'/str(pop)/'selection.json'),parent_catalog_sha256=shared.sha256(parent_catalog),preparation_source_sha256=shared.sha256(Path(__file__)))
    common.write_json(out/'selection.json',selection)
    common.write_json(out/'status.json',dict(population_id=pop,n_selected=len(selected),n_retained=60,n_new=limit_additions,
        n_unresolved=sum(not Path(p['snapshot']).exists() for p in selected),n_exact_diagnosis_checks=len(attempts),n_clinical_rejections=sum(a['diagnosis_eligible'] is False for a in attempts),complete=True))
    print(f'Population {pop}: nested expansion ready',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['freeze','catalog','prepare'])
    p.add_argument('--inputs',type=Path,required=True);p.add_argument('--old-inputs',type=Path);p.add_argument('--bayes-root',type=Path,default=shared.ROOT.parent/'bayes-vpop-paper')
    p.add_argument('--parent-run',type=Path);p.add_argument('--parent-catalog',type=Path);p.add_argument('--population',type=int);p.add_argument('--output',type=Path);p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.action=='freeze':freeze_population_parameters(args.inputs,args.old_inputs,args.bayes_root)
    elif args.action=='catalog':collect_parent(args.parent_run,args.output)
    else:prepare_population(args.inputs,args.parent_catalog,args.old_inputs,args.output,args.population,args.workers)


if __name__=='__main__':main()
