import numpy as np

from reduce.reduce_bounds import diameter_cm, trajectory_bounds


def volume_ml(diameter):
    return np.pi * np.asarray(diameter) ** 3 / 6.0


def test_trajectory_bounds_use_window_maxima():
    time = [0, 100, 120, 1000, 7300]
    diameter = [0.2, 1.5, 1.2, 3.0, 2.5]
    lower, upper = trajectory_bounds(time, volume_ml(diameter))
    assert np.isclose(lower, 1.5)
    assert np.isclose(upper, 3.0)
    assert np.allclose(diameter_cm(volume_ml(diameter)), diameter)


def test_incomplete_trajectory_has_no_bounds():
    lower, upper = trajectory_bounds([0, 120], volume_ml([0.2, 1.0]))
    assert np.isnan(lower)
    assert np.isnan(upper)


def test_interpolates_at_early_window_boundary():
    time = [0, 100, 140, 7300]
    diameter = [0.2, 1.4, 1.8, 3.0]
    lower, _ = trajectory_bounds(time, volume_ml(diameter))
    assert np.isclose(lower, 1.6)
