"""Run one final biological question in one posterior population.

Pairs all branches within a shared diagnosis state. Saves compressed native
trajectories, immutable simulation identities, corrected flux budgets, numerical
controls and nested patient summaries. Resume with the same command.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import fcntl
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import pandas as pd
from paper.analysis.confirmation import reproduce_mechanisms as common
from paper.analysis.experiments.stroma import caf_growth_diagnostic as caf_replay
from paper.analysis.experiments.stroma import collagen_growth_diagnostic as col_replay
from paper.analysis.experiments.nivolumab import progenitor_source_experiment as sources
from paper.analysis.native import build_final_mechanism_runner as native

shared, followup, caf, mac, barrier, pex = common.shared, common.followup, common.caf, common.mac, common.barrier, common.pex
REPLAY_ENV = {'collagen_self':'PDAC_COLLAGEN_GROWTH_GATE_REFERENCE',
              'collagen_replay':'PDAC_COLLAGEN_GROWTH_GATE_REFERENCE',
              'caf_self':'PDAC_CAF_GROWTH_SUPPORT_REFERENCE',
              'caf_replay':'PDAC_CAF_GROWTH_SUPPORT_REFERENCE',
              'kill_replay':'PDAC_PD1_KILL_REFERENCE', 'space_replay':'PDAC_PEX_SPACE_REFERENCE'}
SOURCE_CASES = {'cap1_renewal2':(1.,'renewal',2.), 'cap25_renewal2':(25.,'renewal',2.),
                'cap1_inflow4':(1.,'inflow',4.), 'cap25_inflow4':(25.,'inflow',4.)}
EXTRA = ('cd8_killing','cd8_kill_rate_per_cancer','pd1_killing_access','natural_space','used_space',
         'antibody_occupancy','cancer_capacity','cancer_proliferation','pex_inflow','reinvigoration',
         'progenitor_differentiation','new_progenitor_source','used_caf_growth_support','used_collagen_growth_gate')
MEASURES = common.MEASURES + EXTRA


def branches(question, days=(21,90)):
    arms = ('untreated','cy_only','gvax','nivo') if question==1 else (('gvax','nivo') if question==6 else ('cy_only','gvax'))
    interventions = {1:(),2:('production_50pct','collagen_self','collagen_replay'),
        3:('production_50pct','cxcl12_tenth','combined_tenth'),
        4:('toward_iCAF','toward_myCAF','CAF_death_4x','caf_self','caf_replay'),
        5:('recruitment_tenth','M1_transition_4x'),
        6:('kill_replay','space_replay','capacity_25x',*SOURCE_CASES)}[question]
    return [(case,arm,day) for day in days for case in ('original','production_control',*interventions) for arm in arms]


def parameters(params, case):
    if case in ('production_50pct','collagen_replay'):
        return common.collagen.intervention(params,.5)
    if case in ('toward_iCAF','toward_myCAF','CAF_death_4x','caf_replay'):
        return caf.intervention(params,'toward_iCAF' if case=='caf_replay' else case)
    if case in ('cxcl12_tenth','combined_tenth','recruitment_tenth','M1_transition_4x'):
        return common.altered(params,case)
    changed=dict(params)
    if case=='capacity_25x' or case in SOURCE_CASES:
        changed['rho_pex_max']*=25. if case=='capacity_25x' else SOURCE_CASES[case][0]
    return changed


def correct_exports(raw,names,params,absolute,case,reference):
    corrected=raw.copy()
    if case in ('collagen_self','collagen_replay'):
        phi=raw[:,names.index('phi_collagen')]
        p={**followup.DEFAULTS,**params}; gate=p['phi_col_50_Kmax']/(phi+p['phi_col_50_Kmax'])
        j=names.index('C_max')
        corrected[:,j]=col_replay.corrected_capacity(raw[:,j],gate,absolute,reference)
    elif case in ('caf_self','caf_replay'):
        natural,_,_=caf.derive(raw,names,params)
        j=names.index('C_max')
        corrected[:,j]=caf_replay.corrected_capacity(raw[:,j],natural['collagen_growth_gate'],natural['caf_growth_support'],absolute,reference)
    elif case=='kill_replay':
        j=names.index('k_C_Tcell_eff')
        used=raw[:,names.index('diagnostic_kill_base')]*np.interp(absolute,reference[:,0],reference[:,1])
        corrected[:,names.index('R_Tcell')]+=(used-raw[:,j])*raw[:,names.index('V_T.C1')]
        corrected[:,j]=used
    return corrected


def analyze(prefix,params,snapshot,case,reference=None,rate=0.):
    raw,header,names,ns=common.read_saved(prefix)
    t=header.time_days; absolute=(t+shared.QsthHeader.parse(snapshot).t_diagnosis_days)*86400
    if t[0]!=0 or np.any(np.diff(t)<=0): raise ValueError('invalid time grid')
    corrected=correct_exports(raw,names,params,absolute,case,reference)
    # CAF decomposition is checked on natural exports before replacing capacity.
    values,native_error,cap_error=caf.derive(raw,names,params)
    mv,_=mac.derive(raw,names,params); values.update(mv)
    bv,_=barrier.derive(corrected,names,params); values.update(bv)
    pv,death_error=pex.derive(corrected,names,params,absolute,reference if case=='space_replay' else None); values.update(pv)
    values['new_progenitor_source']=np.zeros_like(t)
    if case in SOURCE_CASES:
        mode=SOURCE_CASES[case][1]
        capacity=params['rho_pex_max']*values['tumor_volume_ml']+1
        values['new_progenitor_source']=sources.source_flux(values['progenitor_cd8'],capacity,mode,rate)
        values['progenitor_net']+=values['new_progenitor_source']
    values['used_caf_growth_support']=np.interp(absolute,reference[:,0],reference[:,1]) if case in ('caf_self','caf_replay') else values['caf_growth_support']
    values['used_collagen_growth_gate']=np.interp(absolute,reference[:,0],reference[:,1]) if case in ('collagen_self','collagen_replay') else values['collagen_growth_gate']
    if not all(np.isfinite(v).all() for v in values.values()): raise ValueError('nonfinite derived values')
    budget=followup.integrate_budget(t,values['cancer_cells'],values)
    checks={k:v for k,v in budget.items() if k.endswith('relative_residual')}
    checks.update(caf.caf_budgets(t,values)); checks.update(mac.macrophage_budgets(t,values))
    checks.update(sources.lineage_budgets(t,values))
    for state,prod,deg in [('collagen_mass','collagen_production','collagen_degradation'),('cxcl12_amount','cxcl12_production','cxcl12_degradation')]:
        checks[state+'_balance_relative_residual']=barrier.balance_error(t,values,state,prod,deg)
    row={k:float(values[k][-1]) for k in MEASURES}
    row.update(budget); row.update(checks)
    row.update(native_death_flux_relative_error=death_error,capacity_relative_error=cap_error,
        initial_species_sha256=hashlib.sha256(raw[0,:ns].tobytes()).hexdigest(),endpoint_day=float(t[-1]),
        maximum_export_gap_hours=float(np.diff(t).max()*24),baseline_cancer_cells=float(values['cancer_cells'][0]))
    for k in ('functional_cd8','cd8_kill_rate_per_cancer','pd1_killing_access','antibody_occupancy','central_cd8','cd8_entry_rate','cd8_entry_access','new_progenitor_source','pex_inflow','reinvigoration'):
        row['integrated_'+k+'_day0_end']=float(np.trapezoid(values[k],t))
        row[k+'__day6']=float(np.interp(6,t,values[k]))
    return row, max(checks.values()), absolute, values


def run_patient(patient,pop,params,folder,snapshot,binary,design,source_id,step=3600,timeout=900):
    folder.mkdir(parents=True,exist_ok=True)
    renderer=shared.ParamXMLRenderer(shared.TEMPLATE)
    original_hash=hashlib.sha256(renderer.render(params)).hexdigest(); snapshot_hash=shared.sha256(snapshot)
    if shared.QsthHeader.parse(snapshot).params_hash!=shared.wire_hash(original_hash): raise ValueError('snapshot parameter binding failed')
    references={}; rows=[]; failures=[]
    for case,arm,day in design:
        prefix=folder/f'{case}__{arm}_day{day}'
        branch_lock=prefix.with_suffix('.lock').open('a')
        try:
            fcntl.flock(branch_lock,fcntl.LOCK_EX)
            changed=parameters(params,case); xml=folder/f'{case}.xml'
            with tempfile.NamedTemporaryFile(dir=folder,delete=False) as temp:
                temp.write(renderer.render(changed)); temporary=Path(temp.name)
            temporary.replace(xml)
            reference=None; refpath=None
            env=common.clean_env(); env['PDAC_DIAGNOSTIC_MAX_STEP_SECONDS']=str(step)
            if case in REPLAY_ENV:
                kind='collagen' if case.startswith('collagen') else 'caf' if case.startswith('caf') else 'kill' if case=='kill_replay' else 'space'
                refarm='gvax' if kind in ('kill','space') else arm
                reference,refpath=references[(kind,refarm,day)]; env[REPLAY_ENV[case]]=str(refpath)
            rate=0.
            if case in SOURCE_CASES:
                _,mode,multiplier=SOURCE_CASES[case]
                p={**followup.DEFAULTS,**params}
                rate=multiplier*sum(p[k] for k in ('k_pex_diff','k_pex_death','k_pex_reflux'))
                env.update(PDAC_PEX_SOURCE_MODE=mode,PDAC_PEX_SOURCE_RATE_DAY=f'{rate:.17g}')
            executable=shared.BINARY if case=='production_control' else binary
            identity=common.digest(dict(binary=shared.sha256(executable),xml=shared.sha256(xml),snapshot=snapshot_hash,
                scenario=shared.sha256(followup.SCENARIOS[arm][day]),drugs=shared.sha256(shared.DRUGS),
                reference=shared.sha256(refpath) if refpath else None,rate=rate,case=case,step=step,cadence=1e-6))
            record=prefix.with_suffix('.json'); old=json.loads(record.read_text()) if record.exists() else {}
            cached=False
            if old.get('simulation_id')==identity and old.get('analysis_id')==source_id:
                compact=prefix.with_suffix('.compact.npz')
                if not compact.is_file() or shared.sha256(compact)!=old['compact_sha256']: raise ValueError('compact trajectory changed')
                for suffix,sha in old['archive_hashes'].items():
                    if suffix!='.bin.gz' and shared.sha256(prefix.with_suffix(suffix))!=sha: raise ValueError('native sidecar changed')
                for path,sha in old.get('reference_hashes',{}).items():
                    if shared.sha256(folder/path)!=sha: raise ValueError('replay reference changed')
                cached=True
            if not cached:
                cmd=[str(executable),'--param',str(xml),'--initial-state',str(snapshot),
                    '--binary-out',str(prefix.with_suffix('.bin')),'--species-out',str(prefix.with_suffix('.species.txt')),
                    '--compartments-out',str(prefix.with_suffix('.comps.txt')),'--rules-out',str(prefix.with_suffix('.rules.txt')),
                    '--t-end-days',str(day),'--min-cadence-hours','0.000001','--scenario',str(followup.SCENARIOS[arm][day]),'--drug-metadata',str(shared.DRUGS)]
                if changed==params: cmd.extend(['--params-hash',shared.wire_hash(original_hash)])
                proc=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=timeout)
                prefix.with_suffix('.log').write_text(proc.stdout+proc.stderr)
                if proc.returncode: raise RuntimeError(proc.stderr[-1600:])
                common.archive(prefix)
            if cached:
                row=old['row']
                if case=='original':
                    for kind in ('collagen','caf','space','kill'):
                        path=folder/f'{kind}__{arm}_day{day}.tsv'
                        references[(kind,arm,day)]=(np.loadtxt(path),path)
            else:
                row,error,absolute,values=analyze(prefix,changed,snapshot,case,reference,rate)
                if abs(row['endpoint_day']-day)>1e-7: raise ValueError('wrong exact endpoint')
                if case!='production_control' and error>followup.BUDGET_TOLERANCE: raise ValueError(f'budget residual {error:.6g}')
                row.update(population_id=pop,sample_index=patient['sample_index'],patient_order=patient['patient_order'],
                    assignment_multiplicity=patient['assignment_multiplicity'],case=case,arm=arm,day=day,
                    snapshot_sha256=snapshot_hash,xml_sha256=shared.sha256(xml),source_rate_day=rate)
                if case=='original':
                    if row['maximum_export_gap_hours']>step/3600+1e-3: raise ValueError('reference grid exceeds maximum step')
                    for kind,key in [('collagen','collagen_growth_gate'),('caf','caf_growth_support'),('space','natural_space'),('kill','pd1_killing_access')]:
                        ref=np.column_stack((absolute,values[key])); path=folder/f'{kind}__{arm}_day{day}.tsv'
                        np.savetxt(path,ref,fmt='%.17g'); references[(kind,arm,day)]=(ref,path)
                # Dense quadrature is finished before compacting. Preserve six-hour
                # plotting series, exact landmarks and all integrated accounting.
                grid=np.unique(np.r_[np.arange(0,day,.25),[0.,6.,7.,float(day)]])
                keys=sorted(values)
                compact=prefix.with_suffix('.compact.npz')
                np.savez_compressed(compact,time_days=grid,names=np.array(keys),
                    values=np.column_stack([np.interp(grid,absolute/86400-shared.QsthHeader.parse(snapshot).t_diagnosis_days,values[k]) for k in keys]))
                with np.load(compact) as check:
                    if not np.isfinite(check['values']).all() or len(check['time_days'])!=len(grid): raise ValueError('compact output verification failed')
                refhashes={path.name:shared.sha256(path) for path in folder.glob(f'*__{arm}_day{day}.tsv')} if case=='original' else {}
                common.write_json(record,dict(simulation_id=identity,analysis_id=source_id,
                    archive_hashes=common.archive_hashes(prefix),compact_sha256=shared.sha256(compact),
                    reference_hashes=refhashes,dense_retention='regenerate from pinned inputs',row=row))
                # Failed numerical/budget checks exit above and retain dense data.
                prefix.with_suffix('.bin.gz').unlink()
            rows.append(row)
        except Exception as exc:
            failures.append(dict(population_id=pop,sample_index=patient['sample_index'],case=case,arm=arm,day=day,error=str(exc)))
        finally:
            fcntl.flock(branch_lock,fcntl.LOCK_UN);branch_lock.close()
    if rows and len({r['initial_species_sha256'] for r in rows})!=1: failures.append(dict(population_id=pop,sample_index=patient['sample_index'],error='initial species differ'))
    if shared.sha256(snapshot)!=snapshot_hash: raise ValueError('snapshot changed')
    return rows,failures


def compare(frame):
    effects=[];controls=[]
    for (pop,index,day),g in frame.groupby(['population_id','sample_index','day']):
        p=g.set_index(['case','arm'])
        if p.index.duplicated().any(): raise ValueError('duplicate branch')
        for (case,arm),a in p.iterrows():
            base=('original',arm)
            if base not in p.index: continue
            is_control=case in ('production_control','collagen_self','caf_self') or (case in ('kill_replay','space_replay') and arm=='gvax')
            if is_control:
                controls.append(dict(population_id=pop,sample_index=index,day=day,case=case,arm=arm,maximum_relative_error=common.endpoint_control_error(a,p.loc[base])))
            if case=='production_control': continue
            comparisons=[]
            if case=='original':
                other={'cy_only':'untreated','gvax':'cy_only','nivo':'gvax'}.get(arm)
                if other: comparisons.append(('original',other))
            else: comparisons.append(base)
            if case=='combined_tenth': comparisons.extend((c,arm) for c in ('production_50pct','cxcl12_tenth'))
            if case=='collagen_replay': comparisons.append(('production_50pct',arm))
            if case=='caf_replay': comparisons.append(('toward_iCAF',arm))
            if case in SOURCE_CASES: comparisons.append(('capacity_25x' if SOURCE_CASES[case][0]==25 else 'original',arm))
            if arm=='nivo' and case!='original': comparisons.append((case,'gvax'))
            if arm=='gvax' and case not in ('original','kill_replay','space_replay') and (case,'cy_only') in p.index: comparisons.append((case,'cy_only'))
            for b in dict.fromkeys(comparisons):
                if b not in p.index: continue
                r=dict(population_id=pop,sample_index=index,day=day,patient_order=a.patient_order,assignment_multiplicity=a.assignment_multiplicity,
                    case=case,arm=arm,comparison=f'{case}:{arm}_vs_{b[0]}:{b[1]}',**common.contrast_values(a,p.loc[b]))
                for k in EXTRA: r[k+'_difference']=float(a[k]-p.loc[b][k])
                effects.append(r)
    return pd.DataFrame(effects),pd.DataFrame(controls)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--selection',type=Path,required=True);p.add_argument('--theta',type=Path,required=True)
    p.add_argument('--question',type=int,choices=range(1,7),required=True)
    p.add_argument('--work-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--binary',type=Path,default=native.BUILD/'qsp_sim_final_mechanisms')
    p.add_argument('--workers',type=int,default=4);p.add_argument('--limit-patients',type=int)
    p.add_argument('--step-seconds',type=int,choices=(3600,1800,900),default=3600)
    args=p.parse_args(); selection=json.loads(args.selection.read_text())
    if shared.sha256(args.theta)!=selection['theta_sha256']: raise ValueError('theta changed')
    if not args.binary.is_file(): raise ValueError('build the diagnostic runner first')
    common.preflight(selection,allow_rebuilt=True)
    design=branches(args.question);patients=selection['patients'][:args.limit_patients]
    source_files=[Path(__file__),Path(common.__file__),Path(caf_replay.__file__),Path(col_replay.__file__),Path(sources.__file__),
                  Path(caf.__file__),Path(mac.__file__),Path(barrier.__file__),Path(pex.__file__),Path(followup.__file__),Path(shared.__file__)]
    source_id=common.digest({str(f.relative_to(shared.ROOT)):shared.sha256(f) for f in source_files})
    identity=dict(selection_sha256=shared.sha256(args.selection),theta_sha256=shared.sha256(args.theta),question=args.question,
        branches=design,patients=patients,source_id=source_id,binary_sha256=shared.sha256(args.binary),
        production_binary_sha256=shared.sha256(shared.BINARY),step_seconds=args.step_seconds,
        scenario_hashes={f'{a}:{d}':shared.sha256(followup.SCENARIOS[a][d]) for _,a,d in design})
    args.output_dir.mkdir(parents=True,exist_ok=True);args.work_dir.mkdir(parents=True,exist_ok=True)
    import fcntl
    lock=(args.work_dir/f'.runner-q{args.question}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    path=args.output_dir/'design.json'
    if path.exists() and common.digest(json.loads(path.read_text()))!=common.digest(identity): raise ValueError('output belongs to another design')
    common.write_json(path,identity)
    theta=pd.read_csv(args.theta).set_index('sample_index'); rows=[]; failures=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(run_patient,patient,selection['population_id'],theta.loc[patient['sample_index']].to_dict(),
            args.work_dir/str(patient['sample_index']),Path(patient['snapshot']),args.binary,design,source_id,args.step_seconds):patient for patient in patients}
        for number,future in enumerate(as_completed(futures),1):
            patient=futures[future]
            try: r,f=future.result();rows.extend(r);failures.extend(f)
            except Exception as exc: failures.append(dict(population_id=selection['population_id'],sample_index=patient['sample_index'],error=str(exc)))
            pd.DataFrame(rows).to_csv(args.output_dir/'endpoints.csv',index=False);common.write_json(args.output_dir/'failures.json',failures)
            print(f'Q{args.question} pop {selection["population_id"]}: {number}/{len(patients)}, {len(failures)} failures',flush=True)
    frame=pd.DataFrame(rows)
    if frame.empty: raise RuntimeError('no completed branches')
    effects,controls=compare(frame)
    effects.to_csv(args.output_dir/'paired_effects_all_completed.csv',index=False);controls.to_csv(args.output_dir/'numerical_controls.csv',index=False)
    invalid={f['sample_index'] for f in failures}
    invalid.update(controls.loc[controls.maximum_relative_error>.001,'sample_index'])
    counts=frame.groupby('sample_index').size(); invalid.update(counts[counts!=len(design)].index)
    primary=effects[~effects.sample_index.isin(invalid)] if len(effects) else effects
    primary.to_csv(args.output_dir/'paired_effects.csv',index=False)
    summaries=[]
    for n in (20,40,60):
        subset=primary[primary.patient_order<n] if len(primary) else primary
        out=common.summarize_effects(subset)
        out['nested_patient_target']=n;summaries.append(out)
    pd.concat(summaries,ignore_index=True).to_csv(args.output_dir/'population_summary.csv',index=False)
    status=dict(question=args.question,population_id=selection['population_id'],n_selected=len(patients),
        n_branches=len(rows),n_failures=len(failures),n_primary=len(patients)-len(invalid),excluded_sample_indices=sorted(map(int,invalid)),
        numerical_controls_pass=not controls.empty and bool((controls.maximum_relative_error<=.001).all()),
        complete=len(rows)==len(patients)*len(design) and not failures)
    common.write_json(args.output_dir/'status.json',status);print(json.dumps(status),flush=True)
    if not status['complete'] or not status['numerical_controls_pass']: raise SystemExit(1)


if __name__=='__main__':main()
