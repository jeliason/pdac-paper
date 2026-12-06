"""Guard dose-boundary integration and paired signed cell accounting."""
import numpy as np
import pytest
from paper.analysis.experiments.nivolumab.nivolumab_cell_balance import integrate,balance_difference


def test_integration_includes_interpolated_window_boundaries():
    t=np.array([0.,5.,7.,10.]);y=2*t+1
    assert integrate(t,y,6.,9.)==pytest.approx(48.)
    with pytest.raises(ValueError):integrate(t,y,-1.,9.)


def test_signed_pair_accounts_for_day6_difference_not_just_endpoint():
    # A two-cell initial difference plus four additional births minus one
    # additional death explains the five-cell endpoint difference.
    control={'E_start':10.,'E_end':12.,'integrated_birth':5.,'integrated_death':3.}
    treated={'E_start':12.,'E_end':17.,'integrated_birth':9.,'integrated_death':4.}
    terms={'birth':('birth',1),'death':('death',-1)}
    contributions,balance=balance_difference(treated,control,terms,'E')
    assert contributions==pytest.approx({'birth':40.,'death':-10.})
    assert balance['start_difference_pct']==pytest.approx(20.)
    assert balance['end_difference_pct']==pytest.approx(50.)
    assert balance['predicted_end_difference_pct']==pytest.approx(50.)
    assert balance['residual_pct']==pytest.approx(0.)


def test_balance_exposes_unresolved_flux_error():
    a={'E_start':10.,'E_end':10.,'integrated_net':0.}
    b={'E_start':10.,'E_end':11.,'integrated_net':.8}
    _,balance=balance_difference(b,a,{'net':('net',1)},'E')
    assert balance['residual_pct']==pytest.approx(2.)
