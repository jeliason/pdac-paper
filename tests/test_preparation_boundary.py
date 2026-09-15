"""Preparation must work without importing the retired inference package."""

import os
from pathlib import Path
import subprocess
import sys


def test_preparation_without_legacy_package():
    root = Path(__file__).resolve().parents[1]
    code = """
import sys
class BlockLegacy:
    def find_spec(self, fullname, path=None, target=None):
        if fullname == 'vpop' or fullname.startswith('vpop.'):
            raise AssertionError('Preparation imported legacy package: ' + fullname)
sys.meta_path.insert(0, BlockLegacy())
from pathlib import Path
from campaign.config import load_config
from campaign.stages.prior import build
from campaign.stages.corpus import build as build_corpus
from campaign.prior import save_prior, read_prior
from bayes_vpop.pool import training_pool
import tempfile
import numpy as np
cfg = load_config(Path('campaign/campaign.yaml'))
prior, _ = build(cfg)
corpus, _, _ = build_corpus(cfg)
assert len(prior.names) == 219
assert len(corpus.rows) == 93
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / 'prior.npz'
    save_prior(path, prior)
    restored = read_prior(path)
    for field in ('mu_0', 'L_sigma_1', 'omega_0', 'L_R', 'logit'):
        np.testing.assert_array_equal(getattr(prior, field), getattr(restored, field))
    assert restored.asserted == prior.asserted
    theta, _ = training_pool(restored.mu_0, restored.L_sigma_1,
        restored.omega_0, restored.L_R, logit=restored.logit,
        n_design=8, n_score=2, seed=7)
    assert theta.shape == (10, 219)
    assert np.isfinite(theta).all() and (theta > 0).all()
    assert (theta[:, restored.logit] < 1).all()
"""
    result = subprocess.run(
        [sys.executable, "-c", code],
        cwd=root,
        env=os.environ.copy(),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
