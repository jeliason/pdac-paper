"""Check selective collagen intervention, concentration units, and interaction scales."""
import numpy as np
import pandas as pd
import pytest
from paper.analysis.experiments.stroma.collagen_vaccine_interaction import intervention,collagen_fluxes,paired_effects,PARAMETER,CASES,MEASURES
from paper.analysis.experiments.treatment.treatment_followup import FLUXES


def test_collagen_intervention_changes_only_production_rate():
    original={PARAMETER:2.,'another_parameter':3.}
    changed=intervention(original,.5)
    assert changed=={PARAMETER:1.,'another_parameter':3.}
    assert original[PARAMETER]==2.
    assert intervention(original,1.)==original
    with pytest.raises(ValueError):intervention(original,0.)


def test_exported_tgfb_is_concentration_not_amount():
    p={PARAMETER:2.,'phi_col_max':.5,'f_col_basal':.2,'TGFb_50_col_sec':1.,'k_col_deg':.1,'k_MMP_M2':.2}
    a=collagen_fluxes(10.,3.,5.,2.,1.,.1,.5,p)
    b=collagen_fluxes(10.,3.,5.,20.,1.,.1,.5,p)
    # Same TGF-beta concentration, myCAF count and collagen fraction: production
    # does not acquire an extra inverse-volume factor from the output conversion.
    assert a[0]==pytest.approx(2.88)
    assert a[0]==pytest.approx(b[0])
    assert a[1]==pytest.approx(3.5)
    assert b[1]==pytest.approx(1.25)
    p[PARAMETER]*=.5
    assert collagen_fluxes(10.,3.,5.,2.,1.,.1,.5,p)[0]==pytest.approx(a[0]/2)


def fixture_frame():
    rows=[]
    cancers={'original':{'cy_only':100.,'gvax':90.},'production_75pct':{'cy_only':120.,'gvax':90.},'production_50pct':{'cy_only':120.,'gvax':110.}}
    for case,factor in CASES.items():
        for arm in ('cy_only','gvax'):
            row={key:1. for key in MEASURES}
            row.update(sample_index=1,day=21,case=case,factor=factor,arm=arm,cancer_cells__baseline=1000.,cancer_cells=cancers[case][arm])
            row.update({f'cumulative_{key}':1. for key in FLUXES})
            rows.append(row)
    return pd.DataFrame(rows)


def test_factorial_interaction_uses_paired_differences_and_reports_scale():
    effects,interactions=paired_effects(fixture_frame())
    p=interactions.set_index('case')
    assert p.loc['original','vaccine_cancer_cells_effect_pct']==pytest.approx(-10.)
    assert p.loc['production_75pct','vaccine_cancer_cells_effect_pct']==pytest.approx(-25.)
    assert p.loc['production_75pct','vaccine_cancer_cells_effect_change_pp']==pytest.approx(-15.)
    assert p.loc['production_75pct','vaccine_cancer_interaction_pct_baseline']==pytest.approx(-2.)
    # The absolute vaccine difference is unchanged, even though a larger Cy
    # control burden makes the relative vaccine effect appear weaker.
    assert p.loc['production_50pct','vaccine_cancer_interaction_pct_baseline']==pytest.approx(0.)
    assert p.loc['production_50pct','vaccine_cancer_cells_effect_change_pp']>0
    cy=effects[(effects.case=='production_75pct')&(effects.arm=='cy_only')].iloc[0]
    assert cy.cancer_cells_change_pct==pytest.approx(20.)


def test_factorial_rejects_changed_starting_burden_and_duplicate_branches():
    frame=fixture_frame()
    frame.loc[0,'cancer_cells__baseline']=1001.
    with pytest.raises(ValueError,match='baselines differ'):paired_effects(frame)
    frame=fixture_frame()
    with pytest.raises(ValueError,match='duplicate'):paired_effects(pd.concat([frame,frame.iloc[[0]]]))
