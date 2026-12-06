"""Check selective source perturbations, flux units, and combined-intervention scales."""
import numpy as np
import pandas as pd
import pytest
from paper.analysis.experiments.stroma import stromal_barrier_comparison as s


def test_selective_collagen_and_two_source_cxcl12_changes():
    p={s.collagen.PARAMETER:2.,s.CX_PARAMETERS[0]:3.,s.CX_PARAMETERS[1]:4.,'unrelated':5.}
    a=s.intervention(p,'cxcl12_half')
    assert a=={s.collagen.PARAMETER:2.,s.CX_PARAMETERS[0]:1.5,s.CX_PARAMETERS[1]:2.,'unrelated':5.}
    b=s.intervention(p,'combined_tenth')
    assert b[s.collagen.PARAMETER]==1. and b[s.CX_PARAMETERS[0]]==pytest.approx(.3) and b[s.CX_PARAMETERS[1]]==pytest.approx(.4)
    assert p[s.collagen.PARAMETER]==2.
    with pytest.raises(ValueError):s.intervention(p,'unknown')


def test_cxcl12_amount_and_source_units():
    p={s.CX_PARAMETERS[0]:.002,s.CX_PARAMETERS[1]:.001,'k_CXCL12_deg':.5}
    amount,source,loss=s.cxcl12_fluxes(10.,2.,2.,3.,p)
    assert amount==20. and source==pytest.approx(7.) and loss==10.
    b=s.cxcl12_fluxes(10.,4.,2.,3.,p)
    assert b[0]==40. and b[1]==source and b[2]==20.


def test_entry_rate_converts_minutes_to_days_and_gates_entry():
    assert s.tumor_entry_rate(.01,2.,10.,100.,10000.,.5,.25)==pytest.approx(18.)
    assert s.tumor_entry_rate(.01,2.,10.,100.,10000.,0.,.25)==0.


def test_mass_balance_handles_fast_production_and_clearance():
    values={'x':np.array([10.,11.,12.]),'p':np.full(3,101.),'d':np.full(3,100.)}
    assert s.balance_error(np.arange(3),values,'x','p','d')==pytest.approx(0.)
    values['x'][-1]=13.
    assert s.balance_error(np.arange(3),values,'x','p','d')==pytest.approx(1/402)


def test_combined_intervention_and_vaccine_comparisons_are_distinct():
    cancer={'original':(100.,90.),'collagen_half':(99.,88.),'cxcl12_half':(95.,80.),
            'combined_half':(90.,65.),'cxcl12_tenth':(90.,70.),'combined_tenth':(80.,40.)}
    rows=[]
    for case in s.CASES:
        for arm,count in zip(s.ARMS,cancer[case]):
            row={key:1. for key in s.MEASURES}
            row.update(sample_index=1,day=90,case=case,arm=arm,cancer_cells=count,cancer_cells__baseline=1000.)
            rows.append(row)
    effects,vaccine,combined=s.compare(pd.DataFrame(rows))
    c=combined[(combined.case=='combined_half')&(combined.arm=='gvax')].iloc[0]
    assert c.stromal_additive_cancer_interaction_pct_baseline==pytest.approx(-1.3)
    assert c.cancer_change_vs_cxcl12_pct==pytest.approx(-18.75)
    assert c.combined_better_than_both_single
    v=vaccine[vaccine.case=='combined_half'].iloc[0]
    assert v.vaccine_cancer_effect_pct==pytest.approx(100*(65/90-1))
    assert np.isnan(s.relative_change(1.,0.))
    assert s.relative_change(0.,1.)==-100.


def test_circulating_pool_can_offset_relief_of_entry_exclusion():
    from paper.analysis.experiments.stroma.stromal_entry_balance import entry_ratio_from_factors
    assert entry_ratio_from_factors(1.,.8,1.,1.25,1.)==pytest.approx(1.)
    assert entry_ratio_from_factors(.9,.8,1.,1.25,1.)==pytest.approx(.9)
