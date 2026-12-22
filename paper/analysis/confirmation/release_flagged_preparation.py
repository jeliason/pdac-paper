"""Release a population with explicit, unreplaced diagnosis-preparation failures.

Retains all 60 selected slots. Missing diagnosis states become recorded patient
failures in each experiment, while successfully prepared patients can run.
Never replaces a selected patient or treats a failed diagnosis as eligible.
Use only after the preparation task has stopped. Numerical recovery is a later
review step, not an outcome-dependent change to the primary selection.
"""
import argparse
import json
from pathlib import Path
from paper.analysis.confirmation import reproduce_mechanisms as common
from paper.analysis.native import run_pex_counterfactuals as shared


def release(inputs,folder,pop):
    plan=json.loads((inputs/'patient_plan.json').read_text())
    if shared.sha256(inputs/'theta.csv')!=plan['theta_sha256']:raise ValueError('theta changed')
    if (folder/'selection.json').exists():raise ValueError('population already has a released selection')
    population=plan['populations'][pop];patients=list(population['patients'])
    failures=json.loads((folder/'preparation_failures.json').read_text())
    attempts=json.loads((folder/'topup_attempts.json').read_text()) if (folder/'topup_attempts.json').exists() else []
    # Only the attempted, unresolved top-up slot can enter as a failure. Later
    # candidates cannot be substituted for a numerical failure.
    if len(patients)<60:
        if not attempts or attempts[-1].get('eligible') is False:raise ValueError('no unresolved top-up attempt')
        patient=next(p for p in population['topup_candidates'] if p['sample_index']==attempts[-1]['sample_index'])
        patients.append(patient);failures.append(attempts[-1])
    if len(patients)!=60:raise ValueError('expected 60 frozen slots')
    errors={p['sample_index']:p['error'] for p in failures}
    selected=[]
    for order,patient in enumerate(patients):
        state=folder/'states'/str(patient['sample_index'])/'diagnosis.qsth'
        p=dict(patient,patient_order=order,snapshot=str(state.resolve()))
        if patient['sample_index'] in errors:
            # Ignore any partial output from the failed native invocation.
            p['snapshot']=str(state.with_name('UNRESOLVED_DIAGNOSIS.qsth').resolve())
            p['preparation_error']=errors[patient['sample_index']]
            p['diagnosis_status']='unresolved'
        else:
            record=json.loads(state.with_name('snapshot.json').read_text())
            if shared.sha256(state)!=record['sha256']:raise ValueError('diagnosis state changed')
            p.update(snapshot_sha256=record['sha256'],diagnosis_days=shared.QsthHeader.parse(state).t_diagnosis_days,diagnosis_status='prepared')
        selected.append(p)
    selection=dict(schema_version=1,population_id=pop,posterior_draw_location=population['posterior_draw_location'],
        patients=selected,theta_sha256=plan['theta_sha256'],required_hashes=plan['required_hashes'],protocol={'days':[21,90]},
        patient_plan_sha256=shared.sha256(inputs/'patient_plan.json'),production_binary_sha256=shared.sha256(shared.BINARY),
        unresolved_diagnosis_patients=sorted(errors),release_policy='No replacement. Run prepared patients and explicitly record failed diagnosis slots for numerical review.')
    common.write_json(folder/'selection.json',selection)
    common.write_json(folder/'flagged_release.json',dict(population_id=pop,n_selected=60,n_prepared=60-len(errors),unresolved=failures))
    print(f'Population {pop}: {60-len(errors)} prepared, {len(errors)} unresolved selected slots retained')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--folder',type=Path,required=True);p.add_argument('--population',type=int,required=True)
    args=p.parse_args();release(args.inputs,args.folder,args.population)


if __name__=='__main__':main()
