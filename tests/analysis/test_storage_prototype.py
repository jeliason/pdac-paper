import json
import numpy as np
from paper.analysis.storage.measure_reduced_outputs import KEYS,retained_time_mask,prototype,sha


def test_daily_mask_keeps_treatment_transients_and_landmarks():
    t=np.arange(0,21.25,.25);kept=t[retained_time_mask(t)]
    assert {0.,1.,5.25,6.,6.25,7.,7.75,9.,21.}<=set(kept)
    assert .25 not in kept and 10.5 not in kept


def test_prototype_preserves_records_and_does_not_change_sources(tmp_path):
    folder=tmp_path/'patient';folder.mkdir();t=np.arange(0,21.25,.25)
    source=folder/'original__gvax_day21.compact.npz'
    values=np.arange(len(t)*len(KEYS),dtype=float).reshape(len(t),len(KEYS))/7
    np.savez_compressed(source,time_days=t,names=np.array(KEYS),values=values)
    record=folder/'original__gvax_day21.json';record.write_text(json.dumps({'row':{'endpoint':1.2345678901234567,'budget_error':1e-8}}))
    before={p.name:sha(p) for p in folder.iterdir()}
    result=prototype(folder,tmp_path/'prototype')
    assert result['n_branches']==1
    assert before=={p.name:sha(p) for p in folder.iterdir()}
    assert (tmp_path/'prototype/numerical_records_and_references.tar.gz').exists()
