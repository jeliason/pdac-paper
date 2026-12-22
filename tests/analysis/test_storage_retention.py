import inspect
import json
import numpy as np
import pytest
from paper.analysis.storage import retention as r
from paper.analysis.storage import run_patient as runner
from paper.analysis.confirmation import final_experiments as frozen
from paper.analysis.storage.measure_reduced_outputs import KEYS


def patient(folder):
    folder.mkdir();prefix=folder/'original__gvax_day21';t=np.arange(0,21.25,.25)
    names=['extra',*KEYS];values=np.arange(len(t)*len(names),dtype=float).reshape(len(t),len(names))
    np.savez_compressed(prefix.with_suffix('.compact.npz'),time_days=t,names=np.array(names),values=values)
    record={'compact_sha256':r.sha(prefix.with_suffix('.compact.npz')),'row':{'cancer_cells':1.234567891234,'integrated_flux':.987654321}}
    prefix.with_suffix('.json').write_text(json.dumps(record));(folder/'kill__gvax_day21.tsv').write_text('1.2345678901234567\t8.7654321098765432\n')
    return prefix,record


def test_migration_and_resume_preserve_exact_records_and_references(tmp_path):
    folder=tmp_path/'patient';prefix,record=patient(folder)
    original=prefix.with_suffix('.json').read_bytes();ref=(folder/'kill__gvax_day21.tsv').read_bytes()
    result=r.migrate_patient(folder)
    assert result['reduced_branches']==1
    assert not prefix.with_suffix('.json').exists()
    assert (folder/r.ARCHIVE).exists()
    with r.patient_cache(folder):
        assert prefix.with_suffix('.json').read_bytes()==original
        assert (folder/'kill__gvax_day21.tsv').read_bytes()==ref
        r.validate_compact(prefix,record)
    # Repeated migration / restored caches do not modify the scientific record.
    assert r.migrate_patient(folder)['reduced_branches']==0
    with r.patient_cache(folder):
        assert prefix.with_suffix('.json').read_bytes()==original
        prefix.with_suffix('.compact.npz').write_bytes(b'corrupt')
        with pytest.raises(ValueError):r.validate_compact(prefix,record)


def test_detailed_example_keeps_full_curve(tmp_path):
    folder=tmp_path/'patient';prefix,record=patient(folder)
    r.migrate_patient(folder,detailed=True)
    assert r.sha(prefix.with_suffix('.compact.npz'))==record['compact_sha256']


def test_adapter_changes_only_cache_validation_and_plot_retention():
    expected=inspect.getsource(frozen.run_patient).replace('def run_patient(', 'def _run_patient(').replace('step=3600,timeout=900):','step=3600,timeout=900,detailed=False):')
    expected=expected.replace("if not compact.is_file() or shared.sha256(compact)!=old['compact_sha256']: raise ValueError('compact trajectory changed')",'validate_compact(prefix,old)')
    expected=expected.replace('keys=sorted(values)', 'if not detailed:\n                    grid=grid[retained_time_mask(grid)]\n                keys=sorted(values) if detailed else list(KEYS)')
    assert inspect.getsource(runner._run_patient)==expected


def test_directory_lock_serializes_independent_workers(tmp_path):
    import time
    from concurrent.futures import ThreadPoolExecutor
    folder=tmp_path/'locked';active=[];events=[]
    def worker(index):
        with r.directory_lock(folder):
            assert not active;active.append(index);events.append(index);time.sleep(.03);active.remove(index)
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(worker,range(4)))
    assert sorted(events)==list(range(4))
    assert not (folder/'.retention-owner').exists()


def test_invalid_cache_record_is_preserved_for_regeneration(tmp_path):
    folder=tmp_path/'patient';prefix,record=patient(folder)
    original=prefix.with_suffix('.json').read_bytes()
    prefix.with_suffix('.compact.npz').write_bytes(b'invalid')
    with r.patient_cache(folder,repair=True):
        assert not prefix.with_suffix('.json').exists()
        saved=list(folder.glob('RECOVERED_*.json'));assert len(saved)==1
        assert saved[0].read_bytes()==original


def test_numerical_only_review_keeps_original_record_and_resumes(tmp_path):
    folder=tmp_path/'patient';prefix,record=patient(folder)
    original=prefix.with_suffix('.json').read_bytes()
    with r.patient_cache(folder):r.discard_review_plots(folder)
    assert not prefix.with_suffix('.compact.npz').exists()
    with r.patient_cache(folder):
        assert prefix.with_suffix('.json').read_bytes()==original
        r.validate_compact(prefix,record)
        assert (folder/'kill__gvax_day21.tsv').exists()


def test_transient_file_error_retries_without_becoming_numerical_failure(tmp_path,monkeypatch):
    attempts=[]
    def simulate(*args,**kwargs):
        attempts.append(1)
        return ([{'endpoint':2.}], [{'error':'[Errno 116] Stale file handle'}] if len(attempts)==1 else [])
    monkeypatch.setattr(runner,'_run_patient',simulate);monkeypatch.setattr(runner,'sleep',lambda _:None)
    rows,failures=runner.run_patient({'patient_order':1},0,{},tmp_path/'patient',None,None,[],'test')
    assert rows==[{'endpoint':2.}] and not failures and len(attempts)==2
    with r.patient_cache(tmp_path/'patient'):
        assert list((tmp_path/'patient').glob('EXECUTION_RETRIES_*.json'))
