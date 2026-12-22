import numpy as np
from paper.analysis.experiments.pathway_audits.audit_delivery_and_feedback import steady_other_loss,conditional_pool_ratio


def test_steady_elimination_preserves_peripheral_recycling():
    death,qin_per_min,qout,ktum,supply=.1,.25,24.,2.,10000.
    qin=qin_per_min*1440
    loss=steady_other_loss(death,qin_per_min,qout)
    central=supply/(loss+ktum);peripheral=qin*central/(qout+death)
    assert np.isclose(supply+qout*peripheral-(death+qin+ktum)*central,0,atol=1e-8)
    assert np.isclose(qin*central-(qout+death)*peripheral,0,atol=1e-8)
    assert loss<death+qin


def test_opening_entry_can_lower_pool_without_lowering_supply():
    loss=steady_other_loss(.1,.25,24.)
    pool_ratio=conditional_pool_ratio(2.,4.,loss)
    entry_ratio=2*pool_ratio
    assert 0<pool_ratio<1
    assert 1<entry_ratio<2


def test_zero_death_supply_ceiling():
    loss=steady_other_loss(0.,.25,24.)
    assert loss==0
    pool_ratio=conditional_pool_ratio(2.,4.,loss)
    assert np.isclose(pool_ratio,.5)
    assert np.isclose(2*pool_ratio,1)
