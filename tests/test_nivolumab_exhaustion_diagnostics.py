"""Guard endpoint identity and separation of denominator/population effects."""
import pandas as pd
import pytest
from paper.analysis.nivolumab_exhaustion_diagnostics import population_diagnostics


def frame():
    rows=[]
    for population_id, factor in [(1,2), (2,.5)]:
        for sample_index in [1,2]:
            row={'population_id':population_id,'sample_index':sample_index}
            for arm, cd8 in [('gvax',.2),('nivo',.2*factor)]:
                row[f'cd8_fraction__{arm}']=cd8
                row[f'progenitor_exhausted_fraction_of_cd8__{arm}']=.1
                row[f'terminally_exhausted_fraction_of_cd8__{arm}']=.2
                row[f'exhausted_cd8_fraction__{arm}']=.3*cd8
            rows.append(row)
    return pd.DataFrame(rows)


def test_denominators_and_posterior_populations_are_kept_separate():
    result=population_diagnostics(frame())
    result=result[~result.deduplicated].set_index(['population_id','feature'])
    assert result.loc[(1,'exhausted_fraction_all_cells'),'median_log2_ratio']==pytest.approx(1)
    assert result.loc[(2,'exhausted_fraction_all_cells'),'median_log2_ratio']==pytest.approx(-1)
    assert result.loc[(1,'exhausted_fraction_of_cd8'),'median_log2_ratio']==pytest.approx(0)
    assert result.loc[(2,'exhausted_fraction_of_cd8'),'median_log2_ratio']==pytest.approx(0)


def test_combined_exhaustion_must_match_progenitor_plus_terminal():
    data=frame()
    data.loc[0,'exhausted_cd8_fraction__nivo']=.01
    with pytest.raises(ValueError,match='does not equal P'):
        population_diagnostics(data)


def test_duplicate_sensitivity_removes_repeated_vectors_within_population_only():
    data=frame()
    result=population_diagnostics(pd.concat([data,data.iloc[:1]],ignore_index=True))
    weighted=result[(result.population_id==1)&(~result.deduplicated)]
    dedup=result[(result.population_id==1)&result.deduplicated]
    assert (weighted.n_patients==3).all()
    assert (dedup.n_patients==2).all()
