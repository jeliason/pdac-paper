import copy
from pathlib import Path
import socket
import pytest
from scripts.migrate_analysis_cache import inventory,verify,cleanup,sha256


def setup(tmp_path):
    root=tmp_path/'local';(root/'tmp/cache').mkdir(parents=True)
    (root/'tmp/cache/raw.bin').write_bytes(b'raw trajectory')
    (root/'input.csv').write_text('inputs')
    spec=dict(cache_roots=['tmp/cache'],retained_input_roots=['input.csv'])
    return root,inventory(root,spec,1)


def test_cleanup_requires_matching_remote_verification_and_preserves_new_files(tmp_path):
    root,m=setup(tmp_path)
    remote=tmp_path/'remote'
    for e in m['files']:
        p=remote/e['path'];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((root/e['path']).read_bytes())
    receipt=verify(remote,m,'manifest-hash',1);receipt['verified_host']='remote-test-host'
    (root/'tmp/cache/new.bin').write_bytes(b'new data')
    result=cleanup(root,m,'manifest-hash',receipt,1)
    assert result['removed_files']==1
    assert not (root/'tmp/cache/raw.bin').exists()
    assert (root/'tmp/cache/new.bin').exists()
    assert (root/'input.csv').read_text()=='inputs'


def test_changed_local_file_prevents_all_cleanup(tmp_path):
    root,m=setup(tmp_path)
    receipt=dict(complete=True,manifest_sha256='x',n_files=m['n_files'],total_bytes=m['total_bytes'],verified_host='other',verified_root='/other')
    (root/'tmp/cache/raw.bin').write_bytes(b'changed')
    with pytest.raises(ValueError,match='changed file'):cleanup(root,m,'x',receipt,1)
    assert (root/'tmp/cache/raw.bin').exists()


def test_corrupt_remote_file_cannot_produce_receipt(tmp_path):
    root,m=setup(tmp_path)
    (root/'tmp/cache/raw.bin').write_bytes(b'changed')
    with pytest.raises(ValueError):verify(root,m,'x',1)


def test_cleanup_rejects_same_host_receipt(tmp_path):
    root,m=setup(tmp_path)
    receipt=dict(complete=True,manifest_sha256='x',n_files=m['n_files'],total_bytes=m['total_bytes'],verified_host=socket.gethostname(),verified_root='/other')
    with pytest.raises(ValueError,match='another host'):cleanup(root,m,'x',receipt,1)
