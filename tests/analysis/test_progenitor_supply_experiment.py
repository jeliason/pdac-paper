"""Verify pool-limit selectivity and distinguish drug interaction from net benefit."""
import pandas as pd
import pytest
from paper.analysis.experiments.nivolumab.progenitor_supply_experiment import intervention,compare,CASES,MEASURES,PARAMETER


def test_only_full_density_limit_changes_not_unused_headroom():
    p={PARAMETER:100.,'k_reinvig':.3}
    for factor in CASES.values():
        changed=intervention(p,factor)
        assert changed[PARAMETER]==100*factor
        assert changed['k_reinvig']==.3
    assert p[PARAMETER]==100.
    with pytest.raises(ValueError):intervention(p,.5)


def test_stronger_nivolumab_contrast_can_coexist_with_worse_treated_outcome():
    rows=[]
    for case,factor in CASES.items():
        for arm in ('gvax','nivo'):
            row={k:1. for k in MEASURES}
            cancer=(200. if arm=='gvax' else 150.) if case=='capacity_2x' else (100. if arm=='gvax' else 90.)
            row.update(sample_index=1,case=case,arm=arm,day=21,cancer_cells=cancer,cancer_cells__diagnosis=1000.,
              progenitor_cd8__day6=1.5 if case=='capacity_2x' else 1.,functional_cd8__day6=10.,
              progenitor_fraction_cd8_day6=.1,capacity_occupancy_day6=.8)
            rows.append(row)
    effects,interactions=compare(pd.DataFrame(rows))
    g=effects[(effects.case=='capacity_2x')&(effects.arm=='nivo')].iloc[0]
    v=interactions[interactions.case=='capacity_2x'].iloc[0]
    assert v.cancer_cells_nivo_change_pct==pytest.approx(-25.)
    assert v.cancer_cells_nivo_effect_change_pp==pytest.approx(-15.)
    assert g.cancer_cells_change_pct==pytest.approx(100*(150/90-1))
    assert not g.at_least_20pct_fewer_cancer
    assert g.progenitor_day6_fold==1.5
    with pytest.raises(ValueError,match='incomplete'):compare(pd.DataFrame(rows[:-1]))
