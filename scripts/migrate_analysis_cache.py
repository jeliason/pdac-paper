"""Inventory, verify and safely clean up a checksummed research-cache migration.

Run inventory locally, copy files plus inventory to the archive, run verify
there, then bring the receipt back before cleanup. No transfer or deletion is
implicit in inventory/verify. Cleanup removes only unchanged inventoried cache
files and requires a receipt from a different host/root.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import socket
import sys


def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()


def safe_path(root,relative):
    rel=Path(relative)
    if rel.is_absolute() or '..' in rel.parts:raise ValueError('unsafe inventory path')
    path=root/rel
    if not path.resolve().is_relative_to(root.resolve()):raise ValueError('inventory escapes root')
    if path.is_symlink():raise ValueError('symlink in inventory')
    return path


def write_json(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.new')
    temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)


def inventory(root,spec,workers):
    files={};missing=[]
    for kind in ('cache_roots','retained_input_roots'):
        for relative in spec[kind]:
            base=safe_path(root,relative)
            if kind=='cache_roots' and (Path(relative).parts[0]!='tmp' or len(Path(relative).parts)!=2):
                raise ValueError('cache cleanup roots must be explicit direct children of tmp')
            if not base.exists():missing.append(relative);continue
            paths=[base] if base.is_file() else sorted(p for p in base.rglob('*') if p.is_file())
            for path in paths:
                rel=path.relative_to(root).as_posix();safe_path(root,rel)
                if rel in files:raise ValueError('overlapping inventory roots')
                files[rel]=(path,kind=='cache_roots')
    def entry(pair):
        rel,(path,cleanup)=pair;before=path.stat()
        digest=sha256(path);after=path.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise ValueError(f'file changed: {rel}')
        return dict(path=rel,size=after.st_size,sha256=digest,cleanup=cleanup)
    with ThreadPoolExecutor(max_workers=workers) as pool:entries=list(pool.map(entry,sorted(files.items())))
    return dict(schema_version=1,created_utc=datetime.now(timezone.utc).isoformat(),source_root=str(root),
        source_host=socket.gethostname(),missing_roots=missing,cache_roots=spec['cache_roots'],files=entries,
        n_files=len(entries),total_bytes=sum(e['size'] for e in entries),cleanup_bytes=sum(e['size'] for e in entries if e['cleanup']))


def check_entries(root,entries,workers):
    def check(e):
        path=safe_path(root,e['path'])
        if not path.is_file() or path.stat().st_size!=e['size'] or sha256(path)!=e['sha256']:
            raise ValueError(f'missing or changed file: {e["path"]}')
    with ThreadPoolExecutor(max_workers=workers) as pool:list(pool.map(check,entries))


def verify(root,manifest,manifest_hash,workers):
    check_entries(root,manifest['files'],workers)
    return dict(schema_version=1,complete=True,manifest_sha256=manifest_hash,verified_root=str(root),
        verified_host=socket.gethostname(),verified_utc=datetime.now(timezone.utc).isoformat(),
        n_files=manifest['n_files'],total_bytes=manifest['total_bytes'])


def cleanup(root,manifest,manifest_hash,receipt,workers):
    if not receipt.get('complete') or receipt.get('manifest_sha256')!=manifest_hash:
        raise ValueError('complete matching remote receipt required')
    if receipt.get('n_files')!=manifest['n_files'] or receipt.get('total_bytes')!=manifest['total_bytes']:
        raise ValueError('receipt totals differ')
    if receipt.get('verified_host')==socket.gethostname() or receipt.get('verified_root')==str(root):
        raise ValueError('receipt must identify another host and root')
    if manifest['source_root']!=str(root):raise ValueError('cleanup root differs from source')
    entries=[e for e in manifest['files'] if e['cleanup']]
    allowed={Path(p) for p in manifest['cache_roots']}
    for e in entries:
        rel=Path(e['path'])
        if not any(base in rel.parents for base in allowed):raise ValueError('cleanup entry outside approved cache roots')
    # Validate all inputs before deleting any. A changed/new file never gets removed.
    check_entries(root,entries,workers)
    removed=0
    for e in entries:
        path=safe_path(root,e['path'])
        if path.stat().st_size!=e['size'] or sha256(path)!=e['sha256']:raise ValueError('file changed during cleanup')
        path.unlink();removed+=e['size']
    for relative in manifest['cache_roots']:
        base=safe_path(root,relative)
        if base.is_dir():
            for path in sorted((p for p in base.rglob('*') if p.is_dir()),key=lambda p:len(p.parts),reverse=True):
                try:path.rmdir()
                except OSError:pass
            try:base.rmdir()
            except OSError:pass
    return dict(removed_files=len(entries),removed_bytes=removed,retained_inputs=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['inventory','verify','cleanup'])
    p.add_argument('--root',type=Path,required=True);p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--spec',type=Path);p.add_argument('--receipt',type=Path);p.add_argument('--workers',type=int,default=4)
    args=p.parse_args();root=args.root.resolve()
    if args.workers<1:p.error('positive worker count required')
    if args.action=='inventory':
        if args.spec is None:p.error('inventory requires --spec')
        if args.manifest.exists():p.error('inventory exists. Use a new filename.')
        result=inventory(root,json.loads(args.spec.read_text()),args.workers);write_json(args.manifest,result)
        args.manifest.with_suffix('.files0').write_bytes(b''.join(e['path'].encode()+b'\0' for e in result['files']))
        print(json.dumps({k:result[k] for k in ('n_files','total_bytes','cleanup_bytes','missing_roots')},indent=2));return
    manifest=json.loads(args.manifest.read_text());digest=sha256(args.manifest)
    if args.receipt is None:p.error('verify and cleanup require --receipt')
    if args.action=='verify':
        result=verify(root,manifest,digest,args.workers);write_json(args.receipt,result)
    else:result=cleanup(root,manifest,digest,json.loads(args.receipt.read_text()),args.workers)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
