"""Shared artifacts must match both paper selections before anything is staged."""
import hashlib
import json
from pathlib import Path
import pytest
from scripts.stage_bayes_inputs import stage


def setup(tmp_path):
    bayes, app = tmp_path / 'bayes', tmp_path / 'app'
    (bayes / 'config').mkdir(parents=True)
    (bayes / 'artifacts').mkdir()
    (app / 'paper').mkdir(parents=True)
    hashes = {}
    for name in ['prior.npz', 'fit.npz']:
        content = name.encode()
        (bayes / 'artifacts' / name).write_bytes(content)
        hashes[name] = hashlib.sha256(content).hexdigest()
    (bayes / 'config/pdac_bundle.json').write_text(json.dumps({'files': {
        'artifacts/' + name: {'sha256': digest} for name, digest in hashes.items()}}))
    (app / 'paper/numbers.json').write_text(json.dumps({'source': {'artifacts': hashes}}))
    return bayes, app


def test_shared_inputs_stage_and_repeat_without_duplication(tmp_path):
    bayes, app = setup(tmp_path)
    assert stage(bayes, app) == 2
    assert stage(bayes, app) == 0
    assert (bayes / 'artifacts/prior.npz').samefile(app / 'artifacts/prior.npz')


def test_conflict_preflight_preserves_existing_files(tmp_path):
    bayes, app = setup(tmp_path)
    (app / 'artifacts').mkdir()
    (app / 'artifacts/fit.npz').write_bytes(b'other release')
    with pytest.raises(ValueError, match='Conflicting'):
        stage(bayes, app)
    assert not (app / 'artifacts/prior.npz').exists()
    assert (app / 'artifacts/fit.npz').read_bytes() == b'other release'


def test_corrupt_shared_source_is_refused(tmp_path):
    bayes, app = setup(tmp_path)
    (bayes / 'artifacts/fit.npz').write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='Changed shared'):
        stage(bayes, app)
    assert not (app / 'artifacts').exists()
