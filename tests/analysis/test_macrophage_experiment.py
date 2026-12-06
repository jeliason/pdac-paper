"""Check macrophage intervention selectivity, units, and state conservation."""
import numpy as np
import pytest
from paper.analysis.experiments.macrophages.macrophage_experiment import intervention,macrophage_fluxes,CASES
from paper.analysis.experiments.treatment.treatment_followup import DEFAULTS


def state():
    return {k:np.array([v]) for k,v in {'V_T.Mac_M1':3.,'V_T.Mac_M2':7.,'V_T':2.,'C_total':100.,'V_T.CCL2':1.,'H_vasc':.8,'phi_M2_skew':.4,'H_IL12':0.,'V_T.IFNg':.0005}.items()}


def test_only_declared_recruitment_or_repolarization_parameter_changes():
    p={**DEFAULTS,'unrelated':3.}
    for case,factors in CASES.items():
        changed=intervention(p,case)
        assert {k for k in p if p[k]!=changed[k]}==set(factors)
        for k,factor in factors.items():assert changed[k]==pytest.approx(p[k]*factor)
    assert set(CASES['M1_transition_4x'])=={'k_M1_pol'}
    assert p=={**DEFAULTS,'unrelated':3.}


def test_repolarization_conserves_macrophage_numbers_at_fixed_state():
    c=state();p=DEFAULTS;base=macrophage_fluxes(c,p)
    shifted=macrophage_fluxes(c,intervention(p,'M1_transition_4x'))
    assert shifted['mac_to_m1']==pytest.approx(4*base['mac_to_m1'])
    for v in (base,shifted):
        assert v['mac_m1_net']+v['mac_m2_net']==pytest.approx(v['mac_recruitment']-v['mac_clearance']-v['mac_death'])
    assert shifted['mac_m1_net']+shifted['mac_m2_net']==pytest.approx(base['mac_m1_net']+base['mac_m2_net'])
    reduced=macrophage_fluxes(c,intervention(p,'recruitment_half'))
    assert reduced['mac_recruitment']==pytest.approx(.5*base['mac_recruitment'])
    assert reduced['mac_to_m1']==pytest.approx(base['mac_to_m1'])


def test_ifng_nm_output_converts_to_pm_response_coefficient():
    c=state();p={**DEFAULTS,'k_IFNg_response':.2}
    v=macrophage_fluxes(c,p)
    # .0005 nM = .5 pM, so the IFN-gamma response is .2 * .5 = .1.
    assert v['mac_m1_gate']==pytest.approx(.1)
    assert v['mac_to_m1']==pytest.approx(p['k_M1_pol']*7*.1)
    c['V_T.IFNg']=np.array([1.])
    assert macrophage_fluxes(c,p)['mac_m1_gate']==pytest.approx(1.)


def test_native_signed_crowding_is_reported_not_silently_clipped():
    c=state();p={**DEFAULTS,'rho_Mac_max':1.,'cell':1.}
    v=macrophage_fluxes(c,p)
    assert v['mac_recruitment_crowding'][0]<0
    assert v['mac_recruitment'][0]<0
