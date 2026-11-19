"""Check the rank estimand used in the baseline composition diagnostic."""

import numpy as np
import pytest
from scipy.stats import spearmanr

from paper.analysis.baseline_pex_mechanism import rank_correlation


def test_marginal_rank_correlation_matches_spearman_with_ties():
    x = np.repeat(np.arange(6), 3)
    y = np.array([4, 1, 5, 8, 1, 6, 2, 9, 2, 7, 4, 6, 0, 3, 7, 8, 2, 9])
    assert rank_correlation(x, y) == pytest.approx(spearmanr(x, y).statistic)


def test_partial_rank_estimate_is_symmetric_and_monotone_invariant():
    rng = np.random.default_rng(20261117)
    control = rng.normal(size=200)
    x = control + rng.normal(size=200)
    y = control + rng.normal(size=200)
    rho = rank_correlation(x, y, (control,))
    assert rho == pytest.approx(rank_correlation(y, x, (control,)))
    assert rho == pytest.approx(rank_correlation(np.exp(x), np.exp(y), (np.exp(control),)))
    assert abs(rho) < 0.15
    assert rank_correlation(x, y) > 0.3


def test_fully_explained_predictor_has_no_identifiable_partial_correlation():
    x = np.arange(20)
    with pytest.raises(ValueError, match="completely explain"):
        rank_correlation(x, x[::-1], (x,))


def test_redundant_controls_are_rejected():
    x = np.arange(20)
    with pytest.raises(ValueError, match="linearly dependent"):
        rank_correlation(x, np.roll(x, 3), (x, 2 * x))
