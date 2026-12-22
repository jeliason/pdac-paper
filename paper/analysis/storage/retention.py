"""Transactional plotting reduction and lossless patient-cache packaging.

Original numerical JSON records are never edited. A separate receipt binds a
reduced plot to the original plot hash. Replay TSVs retain every original value.
The patient lock coordinates all six question workers and migration/resumption.
"""
from contextlib import contextmanager
import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile
import os
import socket
import subprocess
import time
import uuid
import numpy as np
from .measure_reduced_outputs import KEYS, retained_time_mask, sha

ARCHIVE='.retained-metadata.tar.gz'
MANIFEST='RETENTION_MEMBERS.json'


def atomic_json(path,data):
    temp=path.with_name(path.name+'.tmp');temp.write_text(json.dumps(data,sort_keys=True)+'\n');temp.replace(path)


def validate_compact(prefix,record):
    path=prefix.with_suffix('.compact.npz')
    receipt=prefix.with_suffix('.retention.json')
    if not path.exists() and receipt.exists():
        r=json.loads(receipt.read_text())
        if r.get('format')=='numerical-only-review-v1' and r['original_compact_sha256']==record['compact_sha256'] and r['record_sha256']==sha(prefix.with_suffix('.json')):
            return
    if not path.is_file():raise ValueError('compact trajectory missing')
    actual=sha(path)
    if actual==record['compact_sha256']:return
    receipt=prefix.with_suffix('.retention.json')
    if not receipt.exists():raise ValueError('compact trajectory changed without retention receipt')
    r=json.loads(receipt.read_text())
    if r['original_compact_sha256']!=record['compact_sha256'] or r['reduced_compact_sha256']!=actual or r['record_sha256']!=sha(prefix.with_suffix('.json')):
        raise ValueError('reduced trajectory provenance differs')


def discard_review_plots(folder):
    """Keep exact review accounting and replay inputs; plots are regenerable."""
    for path in sorted(folder.glob('*.compact.npz')):
        prefix=path.with_name(path.name.removesuffix('.compact.npz'));record_path=prefix.with_suffix('.json')
        if not record_path.exists():continue
        record=json.loads(record_path.read_text());validate_compact(prefix,record)
        atomic_json(prefix.with_suffix('.retention.json'),dict(format='numerical-only-review-v1',original_compact_sha256=record['compact_sha256'],discarded_compact_sha256=sha(path),record_sha256=sha(record_path),reason='Numerical review retains exact endpoint, integral, budget, provenance and dense replay records. Plotting curves regenerate from pinned inputs.'))
        path.unlink()


def reduce_compact(path):
    prefix=path.with_name(path.name.removesuffix('.compact.npz'))
    record_path=prefix.with_suffix('.json')
    if not record_path.exists():return False
    record=json.loads(record_path.read_text());validate_compact(prefix,record)
    with np.load(path,allow_pickle=False) as old:
        names=old['names'].tolist();t=old['time_days'];values=old['values']
        if not set(KEYS)<=set(names):raise ValueError('missing retained plotting fields')
        mask=retained_time_mask(t);indices=[names.index(k) for k in KEYS]
        if names==list(KEYS) and mask.all():return False
        arrays=dict(time_days=t[mask],names=np.array(KEYS),values=values[mask][:,indices])
    temp=path.with_name(path.name+'.tmp')
    with temp.open('wb') as handle:np.savez_compressed(handle,**arrays)
    with np.load(temp,allow_pickle=False) as check:
        for key,value in arrays.items():
            if not np.array_equal(check[key],value):raise ValueError('retained plotting values changed')
    # Receipt first: interruption leaves either a valid original or reduced plot.
    atomic_json(prefix.with_suffix('.retention.json'),dict(format='daily-key-fields-v1',
        original_compact_sha256=record['compact_sha256'],reduced_compact_sha256=sha(temp),record_sha256=sha(record_path)))
    temp.replace(path);return True


def restore_metadata(folder):
    archive=folder/ARCHIVE
    if not archive.exists():return
    with tarfile.open(archive,'r:gz') as package:
        hashes=json.load(package.extractfile(MANIFEST))
        for name,expected in hashes.items():
            if Path(name).name!=name:raise ValueError('unsafe metadata member')
            data=package.extractfile(name).read()
            if hashlib.sha256(data).hexdigest()!=expected:raise ValueError('metadata archive checksum differs')
            path=folder/name
            # Existing files may be newer after an interrupted run. Native cache
            # validation verifies those files against their own numerical record.
            if not path.exists():
                temporary=path.with_name(path.name+'.'+uuid.uuid4().hex+'.restore');temporary.write_bytes(data);temporary.replace(path)


def pack_metadata(folder):
    files=sorted(p for p in folder.iterdir() if p.is_file() and p.suffix in ('.json','.log','.xml','.tsv','.txt'))
    if not files:return
    hashes={p.name:sha(p) for p in files};temporary=folder/(ARCHIVE+'.'+uuid.uuid4().hex+'.tmp')
    with tarfile.open(temporary,'w:gz',compresslevel=6) as package:
        for path in files:package.add(path,arcname=path.name)
        data=json.dumps(hashes,sort_keys=True).encode();info=tarfile.TarInfo(MANIFEST);info.size=len(data);package.addfile(info,io.BytesIO(data))
    with tarfile.open(temporary,'r:gz') as package:
        for name,expected in hashes.items():
            if hashlib.sha256(package.extractfile(name).read()).hexdigest()!=expected:raise ValueError('packed metadata changed')
    temporary.replace(folder/ARCHIVE)
    for path in files:
        if sha(path)!=hashes[path.name]:raise ValueError('metadata changed while locked')
        path.unlink()


@contextmanager
def directory_lock(folder,timeout=3600):
    """Use atomic mkdir because advisory flock is not reliable across Weka nodes."""
    folder.mkdir(parents=True,exist_ok=True);lock=folder/'.retention-owner';start=time.monotonic()
    while True:
        try:lock.mkdir();break
        except FileExistsError:
            # A preempted Slurm worker cannot release its directory. Only reclaim
            # after the scheduler confirms that exact owning job is no longer active.
            owner=lock/'owner.json'
            try:
                if owner.exists() and time.time()-owner.stat().st_mtime>120:
                    data=json.loads(owner.read_text());dead=False
                    if data.get('slurm_job'):
                        check=subprocess.run(['squeue','-h','-j',data['slurm_job'],'-o','%T'],capture_output=True,text=True)
                        dead=check.returncode==0 and not check.stdout.strip()
                    elif data['host']==socket.gethostname():
                        try:os.kill(data['pid'],0)
                        except ProcessLookupError:dead=True
                    if dead:
                        try:
                            stale=lock.with_name(lock.name+'.stale-'+uuid.uuid4().hex);lock.rename(stale)
                            (stale/'owner.json').unlink();stale.rmdir();continue
                        except FileNotFoundError:pass
            except FileNotFoundError:pass
            if time.monotonic()-start>timeout:raise RuntimeError('STORAGE_GUARD: timed out waiting for patient directory lock')
            time.sleep(.2)
    atomic_json(lock/'owner.json',dict(host=socket.gethostname(),pid=os.getpid(),slurm_job=os.environ.get('SLURM_JOB_ID')))
    try:yield
    finally:(lock/'owner.json').unlink();lock.rmdir()


def repair_records(folder):
    """Preserve invalid cache records for audit, then regenerate their branches."""
    for path in sorted(folder.glob('*__*_day*.json')):
        if path.name.startswith(('RECOVERED_','RECOVERY_')):continue
        prefix=path.with_suffix('')
        try:
            record=json.loads(path.read_text())
            if 'row' not in record or 'compact_sha256' not in record:continue
            validate_compact(prefix,record)
            for suffix,expected in record['archive_hashes'].items():
                if suffix!='.bin.gz' and sha(prefix.with_suffix(suffix))!=expected:raise ValueError('native sidecar checksum differs')
            for name,expected in record.get('reference_hashes',{}).items():
                if sha(folder/name)!=expected:raise ValueError('replay reference checksum differs')
        except (ValueError,OSError) as exc:
            identity=sha(path);saved=folder/f'RECOVERED_{path.stem}_{identity}.json';path.replace(saved)
            atomic_json(folder/f'RECOVERY_{path.stem}.json',dict(original_record_sha256=identity,preserved_record=saved.name,reason=str(exc),action='regenerate from unchanged pinned scientific inputs'))


@contextmanager
def patient_cache(folder,repair=False):
    with directory_lock(folder):
        try:restore_metadata(folder)
        except Exception as exc:
            if not repair:raise RuntimeError(f'STORAGE_GUARD: cannot restore metadata: {exc}') from exc
            archive=folder/ARCHIVE
            if not archive.exists():raise
            saved=folder/f'RECOVERY_ARCHIVE_{uuid.uuid4().hex}.tar.gz';archive.replace(saved)
            atomic_json(folder/f'RECOVERY_ARCHIVE_{saved.stem}.json',dict(preserved_archive=saved.name,reason=str(exc),action='regenerate missing branches from pinned inputs'))
        if repair:repair_records(folder)
        try:yield
        finally:
            try:pack_metadata(folder)
            except Exception as exc:raise RuntimeError(f'STORAGE_GUARD: cannot pack metadata: {exc}') from exc


def migrate_patient(folder,detailed=False):
    before=sum(p.stat().st_size for p in folder.iterdir() if p.is_file());changed=0
    with patient_cache(folder):
        if not detailed:
            for path in sorted(folder.glob('*.compact.npz')):changed+=reduce_compact(path)
    after=sum(p.stat().st_size for p in folder.iterdir() if p.is_file())
    return dict(folder=str(folder),before_bytes=before,after_bytes=after,reduced_branches=changed,detailed=detailed)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--run-root',type=Path,required=True);p.add_argument('--report',type=Path,required=True);p.add_argument('--population',type=int);p.add_argument('--limit',type=int)
    args=p.parse_args();args.report.parent.mkdir(parents=True,exist_ok=True)
    selections=sorted((args.run_root/'patients').glob('*/selection.json'))
    count=0
    with args.report.open('a',buffering=1) as output:
        for selection in selections:
            data=json.loads(selection.read_text());pop=data['population_id']
            if args.population is not None and pop!=args.population:continue
            for patient in data['patients']:
                folder=args.run_root/'shared-cache'/str(pop)/str(patient['sample_index'])
                if not folder.is_dir():continue
                result=migrate_patient(folder,patient['patient_order'] in (0,60));output.write(json.dumps(result)+'\n');count+=1
                if args.limit and count>=args.limit:return


if __name__=='__main__':main()
