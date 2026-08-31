import numpy as np

from reduce.reduce_species import doubling_time


def test_doubling_time_uses_day_90_not_trajectory_end():
    value = doubling_time([[0, 90, 365]], [[1, 2, 32]])
    np.testing.assert_allclose(value, [90])


def test_doubling_time_requires_day_90():
    assert np.isnan(doubling_time([[0, 89, 365]], [[1, 2, 32]])[0])
