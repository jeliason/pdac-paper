"""Test direct compensation through (1-H_PD1) in chronic-antigen exhaustion.

Reuse each patient's original diagnosis state. Replay the original paired
GVAX arm's antigen-route gate in both arms. Other state-dependent parts of
that flux and every other model process evolve freely. The modified runner's
unmodified mode and its self-reference GVAX arm supply numerical controls.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'tmp/matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME',str(ROOT/'tmp/cache'))
from paper.analysis.native import run_pex_counterfactuals as shared
from paper.analysis.native.build_antigen_gate_runner import build, BUILD
from paper.analysis.nivolumab_exhaustion_diagnostics import SCENARIOS
OUT=Path(__file__).resolve().parent
DATA=ROOT/'tmp/antigen_gate_compensation'
CASES=('pinned','rebuilt_original','reference_gate')
ARMS=('gvax','nivo')
ENDPOINTS=('functional_cd8','progenitor_cd8','terminal_cd8','total_cd8','treg','cd8_fraction','cd8_treg')


def branch(binary,params,xml,snapshot,original_hash,snapshot_hash,output,arm,reference=None,expected_species=None):
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash) or shared.sha256(snapshot)!=snapshot_hash:
        raise ValueError('original snapshot binding failed')
    command=[str(binary),'--param',str(xml),'--initial-state',str(snapshot),
             '--params-hash',shared.wire_hash(original_hash),'--binary-out',str(output.with_suffix('.bin')),
             '--species-out',str(output.with_suffix('.species.txt')),
             '--compartments-out',str(output.with_suffix('.comps.txt')),
             '--rules-out',str(output.with_suffix('.rules.txt')),
             '--t-end-days','21','--min-cadence-hours','6',
             '--scenario',str(SCENARIOS[arm]),'--drug-metadata',str(shared.DRUGS)]
    environment=dict(os.environ)
    environment.pop('PDAC_ANTIGEN_GATE_REFERENCE',None)
    if reference is not None:environment['PDAC_ANTIGEN_GATE_REFERENCE']=str(reference)
    process=subprocess.run(command,capture_output=True,text=True,timeout=180,env=environment)
    output.with_suffix('.log').write_text(process.stdout+process.stderr)
    if process.returncode:raise RuntimeError(f'branch failed: {process.stderr[-1200:]}')
    trajectory,header=shared.read_binary_trajectory(output.with_suffix('.bin'))
    species=output.with_suffix('.species.txt').read_text().splitlines()
    names=species+output.with_suffix('.comps.txt').read_text().splitlines()+output.with_suffix('.rules.txt').read_text().splitlines()
    if not np.isfinite(trajectory).all() or len(names)!=trajectory.shape[1]:raise ValueError('invalid trajectory')
    if abs(header.time_days[0])>1e-9 or abs(header.time_days[-1]-21)>1e-8:raise ValueError('branch endpoint not exact day21')
    initial=trajectory[0,:len(species)]
    if expected_species is not None and not np.array_equal(initial,expected_species):raise ValueError('initial species mismatch')
    defaults=shared.CppRunner(shared.BINARY,shared.TEMPLATE).template_defaults
    values=shared.derived_trajectories(trajectory,names,params,defaults)
    if values['pex_available'].min() < -1e-5:raise ValueError('negative progenitor-niche gate')
    values['combined_exhausted']=values['progenitor_cd8']+values['terminal_cd8']
    values['exhausted_fraction']=values['combined_exhausted']/values['total_cd8']*values['cd8_fraction']
    return values,trajectory,names,header,initial


def run_patient(index,params,manifest_hash,diagnostic_binary):
    folder=DATA/str(index);folder.mkdir(parents=True,exist_ok=True)
    record_path=folder/'record.json'
    if record_path.exists():
        old=json.loads(record_path.read_text())
        if old['manifest_hash']==manifest_hash and old['complete']:return old
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    xml_bytes=renderer.render(params)
    original_hash=hashlib.sha256(xml_bytes).hexdigest()
    xml=folder/'original.xml';xml.write_bytes(xml_bytes)
    snapshot=folder/'diagnosis.qsth'
    runner=shared.CppRunner(shared.BINARY,shared.TEMPLATE,healthy_state_yaml=shared.HEALTHY,default_timeout_s=180)
    runner.dump_evolve_state(params,shared.wire_hash(original_hash),snapshot,folder)
    snapshot_hash=shared.sha256(snapshot)
    diagnosis=shared.QsthHeader.parse(snapshot).t_diagnosis_days
    baseline=None;rows=[];reference_path=folder/'gvax_antigen_gate.tsv'
    for case in CASES:
        for arm in ARMS:
            output=folder/f'{case}__{arm}'
            values,trajectory,names,header,initial=branch(
                shared.BINARY if case=='pinned' else diagnostic_binary,params,xml,snapshot,original_hash,snapshot_hash,
                output,arm,reference=reference_path if case=='reference_gate' else None,expected_species=baseline)
            if baseline is None:baseline=initial.copy()
            if case=='pinned' and arm=='gvax':
                gate=1-trajectory[:,names.index('H_PD1_C1')]
                if (gate<0).any() or (gate>1).any():raise ValueError('reference gate outside unit interval')
                np.savetxt(reference_path,np.column_stack(((header.time_days+diagnosis)*86400,gate)),fmt='%.17g')
            row={'sample_index':index,'case':case,'arm':arm,'initial_species_identical':True,
                 'snapshot_sha256':snapshot_hash,'params_sha256':original_hash,
                 'reference_sha256':shared.sha256(reference_path),'trajectory_sha256':shared.sha256(output.with_suffix('.bin')),
                 'minimum_progenitor_gate':float(values['pex_available'].min())}
            for key in (*ENDPOINTS,'combined_exhausted','exhausted_fraction'):
                row[f'{key}__day0']=float(values[key][0]);row[f'{key}__day21']=float(values[key][-1])
            rows.append(row)
    record={'manifest_hash':manifest_hash,'complete':True,'rows':rows}
    record_path.write_text(json.dumps(record,indent=2)+'\n');return record


def contrasts(frame):
    if frame.duplicated(['sample_index','case','arm']).any():raise ValueError('duplicate branches')
    expected={(int(i),case,arm) for i in frame.sample_index.unique() for case in CASES for arm in ARMS}
    if set(frame[['sample_index','case','arm']].itertuples(index=False,name=None))!=expected:raise ValueError('incomplete paired design')
    pivot=frame.pivot(index=['sample_index','case'],columns='arm')
    result=pd.DataFrame(index=pivot.index)
    for endpoint in (*ENDPOINTS,'combined_exhausted','exhausted_fraction'):
        a,b=pivot[f'{endpoint}__day21']['gvax'],pivot[f'{endpoint}__day21']['nivo']
        if (a<=0).any() or (b<=0).any():raise ValueError('positive endpoints required')
        result[f'{endpoint}_nivo_log2']=np.log2(b/a)
        result[f'{endpoint}_nivo_difference']=b-a
    original=result.xs('pinned',level='case')
    for column in list(result):
        result[column+'_interaction']=result[column].to_numpy()-result.index.get_level_values('sample_index').map(original[column]).to_numpy()
    return result.reset_index()


def quantiles(x):
    if not np.isfinite(np.asarray(x,float)).all():raise ValueError('nonfinite summaries')
    return dict(zip(('q10','median','q90'),np.quantile(x,[.1,.5,.9]).tolist()))


def summarize(frame,manifest,indices):
    if set(frame.sample_index)!=set(indices) or not frame.initial_species_identical.all():raise ValueError('identity or baseline checks failed')
    baseline=frame[frame.case=='pinned'].set_index(['sample_index','arm'])
    controls=[]
    for _,row in frame.iterrows():
        old=baseline.loc[(row.sample_index,row.arm)]
        if row.snapshot_sha256!=old.snapshot_sha256 or row.params_sha256!=old.params_sha256:raise ValueError('snapshot or parameters differ')
        for endpoint in (*ENDPOINTS,'combined_exhausted','exhausted_fraction'):
            if row[f'{endpoint}__day0']!=old[f'{endpoint}__day0']:raise ValueError('initial observable mismatch')
        if row.case=='rebuilt_original' or (row.case=='reference_gate' and row.arm=='gvax'):
            error=max(abs(row[f'{key}__day21']/old[f'{key}__day21']-1) for key in (*ENDPOINTS,'combined_exhausted','exhausted_fraction'))
            controls.append({'sample_index':row.sample_index,'case':row.case,'arm':row.arm,'maximum_relative_error':error})
    control_frame=pd.DataFrame(controls)
    error=control_frame.maximum_relative_error.max()
    if error>1e-3:raise ValueError(f'numerical control failed: {error}')
    control_frame.to_csv(OUT/'antigen_gate_compensation_controls.csv',index=False)
    result=contrasts(frame)
    result.to_csv(OUT/'antigen_gate_compensation_patient_contrasts.csv',index=False)
    summaries={case:{key:quantiles(group[key]) for key in result if key not in ('sample_index','case')}
               for case,group in result.groupby('case')}
    report={'scope':'fixed-state diagnostic in one representative posterior population; 80% patient ranges are not posterior uncertainty',
            'n_patients':len(indices),'n_successful_branches':len(frame),'patient_indices':indices,
            'validation':{'identical_initial_species':True,'maximum_numerical_control_relative_error':error},
            'cases':summaries,'manifest':manifest,'endpoints_sha256':shared.sha256(OUT/'antigen_gate_compensation_endpoints.csv')}
    (OUT/'antigen_gate_compensation_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    write_review_and_plot(report)
    print(json.dumps({'validation':report['validation'],'cases':summaries},indent=2))


def write_review_and_plot(report):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Serif','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(11.5,4),constrained_layout=True)
    for ax,key,title,xlabel in [
        (axes[0],'exhausted_fraction_nivo_log2','A  Added-nivolumab exhaustion effect','log2 exhausted-cell fraction contrast'),
        (axes[1],'cd8_treg_nivo_log2','B  Added-nivolumab immune balance effect','log2 CD8/Treg contrast')]:
        for y,case in enumerate(('pinned','reference_gate')):
            q=report['cases'][case][key]
            ax.errorbar(q['median'],y,xerr=[[q['median']-q['q10']],[q['q90']-q['median']]],fmt='o',capsize=3,color='#2166C1')
        ax.set_yticks([0,1],['Current model','Paired GVAX gate replay'])
        ax.set_ylim(1.5,-.5);ax.axvline(0,color='#777777',ls='--',lw=.8)
        ax.set_title(title,loc='left',fontsize=12);ax.set_xlabel(xlabel+'\nMedian and central 80% patient range')
    fig.savefig(OUT/'antigen_gate_compensation.png',dpi=200,bbox_inches='tight');plt.close(fig)
    lines=['# Chronic-antigen gate compensation diagnostic','',
           'The diagnostic replays each patient\'s original GVAX (1-H_PD1) gate in',
           'the chronic-antigen exhaustion flux of both arms. Other components of',
           'that flux and all other processes evolve normally. The original full',
           'diagnosis state and parameters are identical in every branch. This',
           'tests the direct gate coupling, not every feedback on antigen-driven',
           'exhaustion and not the biological truth of an alternative model.','',
           'An isolated executable changes only ReactionFlux54\'s gate; explicit',
           'dense finite-difference Jacobians avoid using an inconsistent symbolic',
           'Jacobian. Production source files and executable are unchanged.','',
           f"Patients: {report['n_patients']}; successful branches: {report['n_successful_branches']}.",
           f"Maximum numerical-control relative error: {report['validation']['maximum_numerical_control_relative_error']:.6g}.",'',
           'Controls include rebuilt-original runs in both arms and gate replay',
           'in the GVAX arm that supplied the reference.','',
           '| Setting | Median exhausted-fraction change (%) | Median CD8/Treg change (%) |',
           '| --- | ---: | ---: |']
    for case,label in [('pinned','Current model'),('reference_gate','Paired GVAX gate replay')]:
        exhausted=report['cases'][case]['exhausted_fraction_nivo_log2']['median']
        balance=report['cases'][case]['cd8_treg_nivo_log2']['median']
        lines.append(f'| {label} | {100*(2**exhausted-1):+.3f} | {100*(2**balance-1):+.3f} |')
    lines+=['','Paired changes in log2 effects (replay minus current, summarized after',
            'subtracting within each patient):','']
    for key in ('exhausted_fraction_nivo_log2_interaction','cd8_treg_nivo_log2_interaction','progenitor_cd8_nivo_log2_interaction','terminal_cd8_nivo_log2_interaction'):
        q=report['cases']['reference_gate'][key]
        lines.append(f"- {key}: {q['median']:+.6f} ({q['q10']:+.6f}, {q['q90']:+.6f}).")
    lines+=['','Ranges describe patients within one representative population.','Reproduce: make paper-antigen-gate-compensation','']
    (OUT/'ANTIGEN_GATE_COMPENSATION_REVIEW.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,default=60);parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    selection=json.loads(shared.SELECTION.read_text())
    if not 1<=args.n<=len(selection['sample_indices']) or args.workers<1:raise ValueError('invalid run size')
    theta_path=ROOT/'artifacts/exact_treatment_pool/theta.csv'
    if shared.sha256(shared.BINARY)!=selection['qsp_sim_sha256'] or shared.sha256(theta_path)!=selection['theta_pool_sha256']:raise ValueError('released binary or pool mismatch')
    binary=build()
    build_manifest=json.loads((BUILD/'build_manifest.json').read_text())
    manifest={'script_sha256':shared.sha256(Path(__file__)),'shared_runner_sha256':shared.sha256(Path(shared.__file__)),
              'selection_sha256':shared.sha256(shared.SELECTION),'theta_sha256':shared.sha256(theta_path),
              'original_binary_sha256':shared.sha256(shared.BINARY),'diagnostic_build':build_manifest,
              'template_sha256':shared.sha256(shared.TEMPLATE),'healthy_state_sha256':shared.sha256(shared.HEALTHY),
              'drugs_sha256':shared.sha256(shared.DRUGS),'scenarios':{arm:shared.sha256(path) for arm,path in SCENARIOS.items()},
              'reference':'paired original GVAX (1-H_PD1_C1), linearly interpolated in absolute solver seconds',
              'cadence_hours':6,'endpoint_day':21}
    manifest_hash=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    indices=selection['sample_indices'][:args.n]
    theta=pd.read_csv(theta_path).set_index('sample_index').loc[indices]
    DATA.mkdir(parents=True,exist_ok=True)
    rows=[]
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs={executor.submit(run_patient,int(i),theta.loc[i].to_dict(),manifest_hash,binary):i for i in indices}
        for future in as_completed(jobs):
            rows.extend(future.result()['rows']);print(f'{len(rows)//6}/{len(indices)} patients complete',flush=True)
    frame=pd.DataFrame(rows).sort_values(['sample_index','case','arm'])
    frame.to_csv(OUT/'antigen_gate_compensation_endpoints.csv',index=False)
    summarize(frame,manifest,indices)


if __name__=='__main__':main()
