"""Guard selective CAF interventions, population conservation, and paired effects."""
import numpy as np
import pandas as pd
import pytest
from paper.analysis.experiments.stroma.caf_state_experiment import intervention,caf_fluxes,compare,CASES,MEASURES,DEATH_KEYS
from paper.analysis.experiments.treatment.treatment_followup import DEFAULTS,FLUXES


def test_interventions_change_only_declared_transition_or_death_coefficients():
    original={**DEFAULTS,'unrelated':123.}
    for case,factors in CASES.items():
        changed=intervention(original,case)
        assert {k for k in changed if changed[k]!=original[k]}==set(factors)
        for key,factor in factors.items():assert changed[key]==pytest.approx(original[key]*factor)
    assert original['unrelated']==123.
    assert set(CASES['CAF_death_4x'])==set(DEATH_KEYS)
    assert 'k_qpsc_death' not in CASES['CAF_death_4x']


def synthetic_state():
    return {key:np.array([value]) for key,value in {
        'V_T.qPSC':100.,'V_T.iCAF':30.,'V_T.myCAF':20.,'V_T.apCAF':10.,
        'V_T.TGFb':1.,'H_IL1_eff':.25,'H_IL6_iCAF':.4,'C_total':200.,'H_stiff_fib':.5}.items()}


def test_reversible_state_transitions_cancel_in_total_caf_balance():
    state=synthetic_state();p={**DEFAULTS,'TGFb_50_CAF_act':1.}
    base=caf_fluxes(state,p);shift=caf_fluxes(state,intervention(p,'toward_myCAF'))
    assert shift['transition_i_to_my']==pytest.approx(2*base['transition_i_to_my'])
    assert shift['transition_my_to_i']==pytest.approx(.5*base['transition_my_to_i'])
    for flux in (base,shift):
        total=sum(flux[name+'_net'] for name in ('icaf','mycaf','apcaf'))
        expected=flux['caf_activation']+flux['caf_proliferation_net']-flux['caf_clearance']-flux['caf_death']
        assert total==pytest.approx(expected)
    assert sum(shift[name+'_net'] for name in ('icaf','mycaf','apcaf'))==pytest.approx(sum(base[name+'_net'] for name in ('icaf','mycaf','apcaf')))
    # TGF-beta output is a concentration. The activation gate here is 1/(1+1).
    assert base['mycaf_activation']==pytest.approx(p['k_PSC_to_myCAF']*100*.5)


def test_signed_logistic_term_is_retained_above_niche():
    state=synthetic_state();state['V_T.iCAF']=np.array([1e12])
    flux=caf_fluxes(state,DEFAULTS)
    assert flux['icaf_proliferation_net'][0]<0


def test_vaccine_interaction_and_caf_fractions_use_paired_scales():
    rows=[]
    for case in CASES:
        for arm in ('cy_only','gvax'):
            row={k:1. for k in MEASURES}
            cancer=(120. if arm=='cy_only' else 90.) if case=='toward_myCAF' else (100. if arm=='cy_only' else 90.)
            row.update(sample_index=1,day=90,arm=arm,case=case,cancer_cells=cancer,cancer_cells__baseline=1000.,mycaf_fraction=.6 if case=='toward_myCAF' else .4)
            row.update({'cumulative_'+k:1. for k in FLUXES});rows.append(row)
    effects,vaccine=compare(pd.DataFrame(rows))
    v=vaccine.set_index('case').loc['toward_myCAF']
    assert v.vaccine_cancer_effect_pct==pytest.approx(-25.)
    assert v.vaccine_cancer_effect_change_pp==pytest.approx(-15.)
    assert v.vaccine_cancer_interaction_pct_baseline==pytest.approx(-2.)
    assert effects[effects.case=='toward_myCAF'].mycaf_fraction_change_pp.to_numpy()==pytest.approx([20.,20.])
    with pytest.raises(ValueError,match='duplicate'):compare(pd.DataFrame(rows+rows[:1]))
