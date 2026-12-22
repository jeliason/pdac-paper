"""Freeze baseline-only patient sampling and prepare shared Linux diagnosis states.

Freeze runs locally with the original Bayes-VPop reconstruction checkout.
Prepare runs once per population on Slurm. Treatment outcomes never determine
patient eligibility or selection. Fresh top-ups use the same posterior population
parameters and eligibility model, with independent patient residuals.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import json
from pathlib import Path
import numpy as np
import pandas as pd
from paper.analysis.confirmation import reproduce_mechanisms as common
from paper.analysis.native import run_pex_counterfactuals as shared


def freeze(out,seed=20261206):
    out.mkdir(parents=True,exist_ok=True)
    baseline=shared.ROOT/'artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet'
    index=shared.ROOT/'artifacts/exact_treatment_pool/patient_index.csv'
    original_theta=common.INPUTS['theta']; meta=shared.ROOT/'artifacts/exact_treatment_pool/pool_meta.json'
    frame=pd.read_parquet(baseline,columns=['sample_index','status'])
    mapping=pd.read_csv(index); theta=pd.read_csv(original_theta)
    valid=mapping.merge(frame,on='sample_index');valid=valid[valid.status==0]
    locations=json.loads(meta.read_text())['posterior_draw_locations']
    plans=[]; needs=[]
    for pop in range(100):
        counts=valid[valid.population_id==pop].sample_index.value_counts()
        rng=np.random.default_rng(np.random.SeedSequence([seed,pop,111]))
        ids=rng.permutation(sorted(counts.index))[:60]
        patients=[dict(sample_index=int(i),assignment_multiplicity=int(counts.loc[i]),origin='released_baseline_valid') for i in ids]
        plans.append(dict(population_id=pop,posterior_draw_location=locations[pop],patients=patients,topup_candidates=[]))
        if len(patients)<60:needs.append(pop)
    extra=[]; reconstruction={}
    if needs:
        from paper.figures import build_posterior_results as results
        from scripts.build_exact_treatment_pool import natural_parameters,RECOVERY_SEED
        sibling=results.default_bayes_vpop_paper();results.require_inputs(sibling)
        post=results.import_bayes_vpop_paper(sibling);draws,actual_locations=results.posterior_draws(post,25)
        if locations!=actual_locations:raise ValueError('posterior draw identities changed')
        recovery=np.random.default_rng(RECOVERY_SEED)
        with np.load(shared.ROOT/'artifacts/prior.npz') as prior:logit=prior['logit'].astype(bool)
        next_id=int(theta.sample_index.max())+1
        for pop,draw in enumerate(draws):
            z_mu,z_w=post.recover(*draw,recovery)
            if pop not in needs:continue
            mu,log_omega=post.parameters_from_z(z_mu,z_w)
            rng=np.random.default_rng(np.random.SeedSequence([seed,pop,222]))
            # Bernoulli rejection yields independent eligibility-weighted draws.
            latent=mu+np.exp(log_omega)*(rng.normal(size=(4000,post.P))@post.L_R.T)
            weights=post.eligibility_probability(latent)
            accepted=np.flatnonzero(rng.random(len(weights))<weights)[:100]
            if len(accepted)<20:raise ValueError('too few top-up candidates')
            natural=natural_parameters(latent[accepted],logit)
            for j,values in zip(accepted,natural):
                extra.append(dict(sample_index=next_id,**dict(zip(post.PARAM_NAMES,values))))
                plans[pop]['topup_candidates'].append(dict(sample_index=next_id,assignment_multiplicity=1,origin='fresh_eligibility_rejection',candidate_index=int(j)))
                next_id+=1
        reconstruction={'source_sha256':shared.sha256(sibling/'tools/pdac_numpy.py'),
            'source_git':__import__('subprocess').check_output(['git','-C',str(sibling),'rev-parse','HEAD'],text=True).strip(),
            'recovery_seed':RECOVERY_SEED,'fresh_seed':seed,'rule':'Independent latent normal residuals, Bernoulli acceptance using released eligibility emulator, then exact diagnosis eligibility. Stop on numerical errors.'}
    selected_ids={p['sample_index'] for plan in plans for p in plan['patients']}
    theta=theta[theta.sample_index.isin(selected_ids)]
    if extra:theta=pd.concat([theta,pd.DataFrame(extra)],ignore_index=True)
    theta.to_csv(out/'theta.csv',index=False,float_format='%.17g')
    required=json.loads((shared.ROOT/'paper/analysis/confirmation/selections/selection_nivolumab_v4.json').read_text())['required_hashes']
    plan=dict(schema_version=1,seed=seed,target_patients=60,nested_sizes=[20,40,60],populations=plans,
        theta_sha256=shared.sha256(out/'theta.csv'),required_hashes=required,topup_reconstruction=reconstruction,
        inputs={'baseline':shared.sha256(baseline),'patient_index':shared.sha256(index),'original_theta':shared.sha256(original_theta),'pool_meta':shared.sha256(meta)},
        selection_policy='Uniform random order of unique baseline-valid released patients, independent of all treatment outcomes. Fresh eligibility-weighted top-ups only where fewer than 60 baseline-valid patients exist. No replacement after treatment or numerical failures.')
    path=out/'patient_plan.json'
    if path.exists() and common.digest(json.loads(path.read_text()))!=common.digest(plan):raise ValueError('existing patient plan differs')
    common.write_json(path,plan);print(json.dumps({'populations':100,'released_patients':len(selected_ids),'topup_populations':needs,'fresh_candidates':len(extra),'theta_sha256':plan['theta_sha256']}))


def prepare_one(patient,params,folder,timeout=900):
    folder.mkdir(parents=True,exist_ok=True)
    xml=folder/'original.xml';xml.write_bytes(shared.ParamXMLRenderer(shared.TEMPLATE).render(params))
    snapshot=folder/'diagnosis.qsth'; record=folder/'snapshot.json'
    identity={k:shared.sha256(p) for k,p in [('binary',shared.BINARY),('template',shared.TEMPLATE),('healthy',shared.HEALTHY),('xml',xml)]}
    if record.exists():
        saved=json.loads(record.read_text())
        if saved['identity']!=identity or saved['sha256']!=shared.sha256(snapshot):raise ValueError('diagnosis cache changed')
    else:
        runner=shared.CppRunner(shared.BINARY,shared.TEMPLATE,healthy_state_yaml=shared.HEALTHY,default_timeout_s=timeout)
        runner.dump_evolve_state(params,shared.wire_hash(identity['xml']),snapshot,folder)
        common.write_json(record,dict(identity=identity,sha256=shared.sha256(snapshot)))
    header=shared.QsthHeader.parse(snapshot)
    if header.params_hash!=shared.wire_hash(identity['xml']):raise ValueError('snapshot parameter binding failed')
    return dict(patient,snapshot=str(snapshot.resolve()),snapshot_sha256=shared.sha256(snapshot),diagnosis_days=header.t_diagnosis_days)


def prepare(inputs,output,pop,workers):
    plan=json.loads((inputs/'patient_plan.json').read_text());theta_path=inputs/'theta.csv'
    if shared.sha256(theta_path)!=plan['theta_sha256']:raise ValueError('theta changed')
    common.preflight({**plan,'protocol':{'days':[21,90]}},allow_rebuilt=True)
    theta=pd.read_csv(theta_path).set_index('sample_index'); population=plan['populations'][pop]
    selected=[]; failures=[];output.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(prepare_one,p,theta.loc[p['sample_index']].to_dict(),output/'states'/str(p['sample_index'])):p for p in population['patients']}
        for future in as_completed(futures):
            patient=futures[future]
            try:selected.append(future.result())
            except Exception as exc:failures.append(dict(patient,error=str(exc)))
    common.write_json(output/'preparation_failures.json',failures)
    if failures:raise RuntimeError(f'{len(failures)} existing baseline-valid patients failed diagnosis. No replacement.')
    lookup={p['sample_index']:p for p in selected};selected=[lookup[p['sample_index']] for p in population['patients']]
    attempts=[]
    for patient in population['topup_candidates']:
        if len(selected)>=plan['target_patients']:break
        try:selected.append(prepare_one(patient,theta.loc[patient['sample_index']].to_dict(),output/'states'/str(patient['sample_index'])))
        except Exception as exc:
            error=str(exc)
            # Native eligibility failures are distinct from solver failures.
            if any(code in error for code in ('EVOLVE_TOO_SLOW','EVOLVE_TOO_FAST','EVOLVE_DEGENERATE')):
                attempts.append(dict(patient,eligible=False,error=error));continue
            attempts.append(dict(patient,error=error));common.write_json(output/'topup_attempts.json',attempts);raise
    common.write_json(output/'topup_attempts.json',attempts)
    if len(selected)!=60:raise RuntimeError('could not reach 60 diagnosis-eligible patients')
    for order,patient in enumerate(selected):patient['patient_order']=order
    selection=dict(schema_version=1,population_id=pop,posterior_draw_location=population['posterior_draw_location'],
        patients=selected,theta_sha256=plan['theta_sha256'],required_hashes=plan['required_hashes'],
        protocol={'days':[21,90]},patient_plan_sha256=shared.sha256(inputs/'patient_plan.json'),
        production_binary_sha256=shared.sha256(shared.BINARY))
    common.write_json(output/'selection.json',selection);print(f'Population {pop}: 60 shared diagnosis states ready',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=('freeze','prepare'))
    p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path)
    p.add_argument('--population',type=int);p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.action=='freeze':freeze(args.inputs)
    else:prepare(args.inputs,args.output,args.population,args.workers)


if __name__=='__main__':main()
