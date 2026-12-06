"""Check that the experimental intervention changes unused niche space safely."""

import pytest
import pandas as pd

from paper.analysis.native.run_pex_counterfactuals import intervention_parameters
from paper.analysis.summarize_pex_counterfactuals import contrasts


@pytest.mark.parametrize("case,factor", [("pex_headroom_half", 0.5), ("pex_headroom_double", 2.0)])
def test_niche_intervention_changes_headroom_and_preserves_existing_cells(case, factor):
    original = {"rho_pex_max": 99.0, "rho_CD8_max": 20.0, "other": 7.0}
    existing_cells, volume = 90.0, 1.0
    result = intervention_parameters(original, case, existing_cells, volume)
    original_capacity = original["rho_pex_max"] * volume + 1
    new_capacity = result["rho_pex_max"] * volume + 1
    assert new_capacity - existing_cells == pytest.approx(factor * (original_capacity - existing_cells))
    assert new_capacity > existing_cells
    assert result["rho_CD8_max"] == original["rho_CD8_max"]
    assert result["other"] == original["other"]
    assert original["rho_pex_max"] == 99


@pytest.mark.parametrize("case,factor", [("renewal_scale_half", 0.5), ("renewal_scale_double", 2.0)])
def test_renewal_intervention_changes_only_its_density_scale(case, factor):
    original = {"rho_pex_max": 99.0, "rho_CD8_max": 20.0, "other": 7.0}
    result = intervention_parameters(original, case, 90.0, 1.0)
    assert result["rho_CD8_max"] == original["rho_CD8_max"] * factor
    assert result["rho_pex_max"] == original["rho_pex_max"]
    assert result["other"] == original["other"]


def test_niche_intervention_rejects_an_initially_overfilled_reservoir():
    with pytest.raises(ValueError, match="unused progenitor niche"):
        intervention_parameters({"rho_pex_max": 99.0, "rho_CD8_max": 20.0}, "pex_headroom_half", 101, 1)


def test_scaling_both_arms_can_change_absolute_gain_without_changing_fold_effect():
    rows = []
    for case, factor in [("original", 1), ("double_cells", 2)]:
        for arm, count in [("untreated", 10), ("cy_only", 15), ("gvax", 20)]:
            total = factor * count
            rows.append({"sample_index": 1, "case": case, "arm": arm,
                         "baseline_pex_fraction": .1, "cd8_treg__day21": total / 4,
                         "total_cd8__day21": total, "functional_cd8__day21": .7 * total,
                         "progenitor_cd8__day21": .1 * total, "terminal_cd8__day21": .2 * total,
                         "treg__day21": 4, "cd8_fraction__day21": total / 1000})
    result = contrasts(pd.DataFrame(rows)).set_index("case").loc["double_cells"]
    assert result.gvax_balance_log2_interaction == pytest.approx(0)
    assert result.gvax_total_cd8_difference_interaction == pytest.approx(10)
