import numpy as np
from paper.analysis.confirmation.prepare_final_expansion import recover_saved_population,canonical_candidate_rows


def test_saved_population_recovery_reproduces_held_out_vectors():
    rng=np.random.default_rng(4);res=rng.normal(size=(100,3));mu=np.array([1.,-2.,.2]);scale=np.array([.2,.5,.3]);latent=mu+res*scale
    natural=np.exp(latent);natural[:,2]=1/(1+np.exp(-latent[:,2]));bounded=np.array([False,False,True])
    recovered,log_scale,held,all_error=recover_saved_population(natural,res,bounded)
    np.testing.assert_allclose(recovered,mu,atol=1e-12);np.testing.assert_allclose(np.exp(log_scale),scale,atol=1e-12)
    assert held<1e-12 and all_error<1e-12


def test_candidate_csv_binding_is_reproducible():
    import io,pandas as pd
    records=[dict(sample_index=50_000_001,a=.12345678901234567,b=1.234567890123456e-10)]
    parsed,rows=canonical_candidate_rows(records,['a','b'])
    final=pd.read_csv(io.StringIO('sample_index,a,b\n'+rows[50_000_001])).set_index('sample_index')
    np.testing.assert_array_equal(parsed.to_numpy(),final.to_numpy())
