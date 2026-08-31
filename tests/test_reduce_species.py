import numpy as np

from reduce.reduce_species import tumor_doublings_90


def test_tumor_doublings_use_day_90_not_trajectory_end():
    value = tumor_doublings_90([[0, 90, 365]], [[1, 2, 32]])
    np.testing.assert_allclose(value, [1])


def test_tumor_doublings_scale_an_early_terminal_trajectory():
    value = tumor_doublings_90([[0, 30]], [[1, 2]])
    np.testing.assert_allclose(value, [3])


def test_tumor_doublings_retain_regression():
    value = tumor_doublings_90([[0, 90]], [[2, 1]])
    np.testing.assert_allclose(value, [-1])
