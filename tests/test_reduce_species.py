import numpy as np

from reduce.reduce_species import tumor_diameter_growth


def test_diameter_growth_uses_day_90_not_trajectory_end():
    c0 = 4 * np.pi / 3 * 1e9
    value = tumor_diameter_growth([[0, 90, 365]], [[c0, 8 * c0, 64 * c0]])
    np.testing.assert_allclose(value, [365 * 2 / 90])


def test_diameter_growth_annualizes_an_early_terminal_trajectory():
    c0 = 4 * np.pi / 3 * 1e9
    value = tumor_diameter_growth([[0, 30]], [[c0, 8 * c0]])
    np.testing.assert_allclose(value, [365 * 2 / 30])


def test_diameter_growth_retains_regression():
    c0 = 4 * np.pi / 3 * 1e9
    value = tumor_diameter_growth([[0, 90]], [[8 * c0, c0]])
    np.testing.assert_allclose(value, [-365 * 2 / 90])
