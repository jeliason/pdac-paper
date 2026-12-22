import numpy as np
import pandas as pd
from paper.analysis.experiments.response_patterns.compare_intervention_responses import CASES,rho,partial_rank_correlation,pair_statistics,summarize_correlations


def test_separate_populations_avoid_pooled_reversal():
    rows=[];a,b=list(CASES)[:2]
    for pop,offset in [(0,0),(1,100)]:
        for i in range(10):
            row={case:offset+i for case in CASES};row[b]=offset+9-i
            rows.append(dict(population_id=pop,day=90,**row))
    f=pd.DataFrame(rows);assert rho(f[a],f[b])>0
    pairs,_=pair_statistics(f)
    summary=summarize_correlations(pairs,['day','intervention_a','intervention_b'])
    target=summary[(summary.intervention_a==a)&(summary.intervention_b==b)].iloc[0]
    assert np.isclose(target.median_rho,-1)
    assert target.n_negative==2


def test_top_quartile_overlap_is_relative_not_absolute_benefit():
    f=pd.DataFrame({case:-np.arange(1,21) for case in CASES})
    f['population_id']=0;f['day']=90
    _,overlap=pair_statistics(f)
    assert (overlap.n_top_a==5).all()
    assert (overlap.n_top_both==5).all()
    assert np.allclose(overlap.enrichment_vs_independence,4)


def test_partial_correlation_undefined_if_control_explains_all_ranks():
    x=np.arange(20.)
    assert np.isnan(partial_rank_correlation(x,x,x))
    assert np.isnan(rho(np.ones(20),x))


def test_partial_correlation_removes_shared_rank_component():
    rng=np.random.default_rng(42);z=rng.normal(size=1000)
    x=5*z+rng.normal(size=1000);y=5*z+rng.normal(size=1000)
    assert rho(x,y)>.9
    assert abs(partial_rank_correlation(x,y,z))<.15
