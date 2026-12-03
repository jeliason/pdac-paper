"""Check lineage survival and marker-mixture bounds used in the diagnostics."""
import numpy as np
import pytest
from paper.analysis.exhaustion_turnover_diagnostics import original_cohort_survival, fixed_mapping_ratio_bounds


def test_terminal_cohort_survival_tracks_old_cells_not_new_influx():
    # If 100 old cells have a ten-day half-life, only 25 of those cells
    # survive twenty days even if new inflow increases the total pool.
    survivors=original_cohort_survival(100,np.log(2)/10,20)
    assert survivors==pytest.approx(25)
    assert survivors/200==pytest.approx(.125)
    with pytest.raises(ValueError,match='nonnegative'):
        original_cohort_survival(100,-.1,20)


def test_all_nonnegative_fixed_marker_maps_obey_component_bounds():
    control=np.array([[.6,.1,.3],[.2,.3,.5]])
    treated=np.array([[.65,.05,.3],[.3,.2,.5]])
    lower,upper=fixed_mapping_ratio_bounds(control,treated)
    # Include state-specific maps and mixtures with strongly unequal weights.
    for weights in [[1,0,0],[0,1,0],[0,0,1],[.1,.8,.3],[1,1,1],[1e-4,1,1e-3]]:
        ratio=(treated@weights)/(control@weights)
        assert np.all(ratio>=lower-1e-12)
        assert np.all(ratio<=upper+1e-12)
    assert lower[0]==pytest.approx(.5)
    assert upper[1]==pytest.approx(1.5)


def test_marker_bound_requires_comparable_cd8_denominators():
    with pytest.raises(ValueError,match='sum to one'):
        fixed_mapping_ratio_bounds([[.2,.1,.1]],[[.3,.1,.1]])
