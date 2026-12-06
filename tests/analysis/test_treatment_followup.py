"""Check follow-up cancer accounting, paired effects, and sustained-onset logic."""
import numpy as np
import pandas as pd
import pytest
from paper.analysis.experiments.treatment.treatment_followup import integrate_budget, first_sustained_day, paired_contrasts, check_scenarios


def test_known_cancer_growth_and_death_budget_closes():
    t=np.array([0.,1.,2.,3.])
    fluxes={'cancer_proliferation':np.full(4,10.),'natural_death':np.full(4,2.),
            'cd8_killing':np.full(4,3.),'macrophage_killing':np.full(4,1.)}
    result=integrate_budget(t,100+4*t,fluxes)
    assert result['cumulative_cancer_proliferation']==pytest.approx(30)
    assert result['cumulative_cd8_killing']==pytest.approx(9)
    assert result['cancer_balance_relative_residual']==pytest.approx(0)
    wrong=integrate_budget(t,100+5*t,fluxes)
    assert wrong['cancer_balance_residual_cells']==pytest.approx(3)


def test_invalid_time_and_negative_flux_rejected():
    f={name:np.ones(3) for name in ['cancer_proliferation','natural_death','cd8_killing','macrophage_killing']}
    with pytest.raises(ValueError,match='increasing'):
        integrate_budget([0,1,1],[10,10,10],f)
    f['cd8_killing']=np.array([1,-1,1])
    with pytest.raises(ValueError,match='nonnegative'):
        integrate_budget([0,1,2],[10,10,10],f)


def test_sustained_onset_ignores_transient_threshold_crossings():
    time=np.arange(8)
    assert first_sustained_day(time,[0,1,1,0,1,1,1,0])==4
    assert first_sustained_day(time,[0,1,1,0,1,1,0,1]) is None


def test_paired_budget_identifies_growth_offsetting_additional_killing():
    common={'sample_index':1,'day':21,'cancer_cells__baseline':100.,'tumor_volume_ml':1.,
            'functional_cd8':20.,'total_cd8':25.,'treg':5.,'cd8_treg':5.,
            'cd8_killing':2.,'cancer_proliferation':5.,'cumulative_natural_death':2.,
            'cumulative_macrophage_killing':3.}
    a={**common,'arm':'cy_only','cancer_cells':110.,'cumulative_cancer_proliferation':20.,'cumulative_cd8_killing':5.}
    b={**common,'arm':'gvax','cancer_cells':115.,'cumulative_cancer_proliferation':35.,'cumulative_cd8_killing':15.}
    result=paired_contrasts(pd.DataFrame([a,b])).iloc[0]
    assert result.comparison=='gvax_vs_cy_only'
    assert result.cancer_cells_difference==5
    assert result.cancer_difference_from_budget==5
    assert result.additional_immune_killing_per_baseline_cancer==pytest.approx(.1)
    b['cancer_cells__baseline']=101
    with pytest.raises(ValueError,match='baselines differ'):
        paired_contrasts(pd.DataFrame([a,b]))


def test_followup_preserves_all_executable_settings_except_stop_time():
    audit=check_scenarios()
    assert set(audit)=={'untreated','cy_only','gvax','nivo'}
    assert all(set(v)=={'21','42','60','90'} for v in audit.values())
    assert all(r['dosing_unchanged'] for horizons in audit.values() for r in horizons.values())
