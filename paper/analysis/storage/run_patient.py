"""Storage-only adapter around the frozen final-six execution routine.

The copied routine below changes only compact-cache validation and plotting
retention. Parameters, native execution, dense quadrature and numerical checks
continue to use the frozen scientific module. Metadata and replay inputs are
losslessly packed between patient calls. Failed dense outputs are retained.
"""
from paper.analysis.confirmation.final_experiments import *
from paper.analysis.storage.retention import patient_cache, validate_compact, repair_records, discard_review_plots
from time import sleep
from paper.analysis.storage.measure_reduced_outputs import KEYS, retained_time_mask


def run_patient(patient,pop,params,folder,snapshot,binary,design,source_id,step=3600,timeout=900,retain_plots=True):
    # One fixed detailed example per posterior population. Other flagged native
    # outputs remain available for numerical review regardless of this choice.
    detailed=patient['patient_order'] in (0,60)
    with patient_cache(folder,repair=True):
        attempts=[]
        for attempt in range(3):
            rows,failures=_run_patient(patient,pop,params,folder,snapshot,binary,design,source_id,step,timeout,detailed)
            transient=[f for f in failures if any(term in f['error'] for term in ('Stale file handle','[Errno 116]','[Errno 2]'))]
            if not transient:
                if not retain_plots:discard_review_plots(folder)
                return rows,failures
            attempts.append(dict(attempt=attempt+1,failures=transient))
            common.write_json(folder/f'EXECUTION_RETRIES_{common.digest(design)[:12]}.json',dict(attempts=attempts))
            repair_records(folder);sleep(.2)
        raise RuntimeError('STORAGE_GUARD: transient file errors persisted after three attempts')


def _run_patient(patient,pop,params,folder,snapshot,binary,design,source_id,step=3600,timeout=900,detailed=False):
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
                validate_compact(prefix,old)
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
                if not detailed:
                    grid=grid[retained_time_mask(grid)]
                keys=sorted(values) if detailed else list(KEYS)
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

