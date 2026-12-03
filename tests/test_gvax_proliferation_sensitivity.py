"""Check intervention isolation and the vaccine-specific comparison."""
import numpy as np
import pandas as pd
import pytest

from paper.analysis.gvax_proliferation_sensitivity import intervention, paired_contrasts


def example():
    rows = []
    for case, gvax, cy in [("original", 20, 10), ("half", 12, 8), ("double", 60, 20)]:
        for arm, count in [("cy_only", cy), ("gvax", gvax)]:
            rows.append({"sample_index": 1, "case": case, "arm": arm,
                         "cd8_treg__day21": count / 4, "total_cd8__day21": count,
                         "functional_cd8__day21": .7 * count,
                         "progenitor_cd8__day21": .1 * count,
                         "terminal_cd8__day21": .2 * count,
                         "treg__day21": 4, "cd8_fraction__day21": count / 1000})
    return pd.DataFrame(rows)


def test_vaccine_interaction_uses_matched_cy_control_and_original():
    result = paired_contrasts(example()).set_index("case")
    assert result.loc["half", "vaccine_balance_log2_interaction"] == pytest.approx(np.log2(12 / 8) - np.log2(20 / 10))
    assert result.loc["double", "vaccine_total_cd8_difference_interaction"] == pytest.approx((60 - 20) - (20 - 10))
    assert result.loc["original", "vaccine_balance_log2_interaction"] == 0


def test_incomplete_patient_pair_is_rejected():
    with pytest.raises(ValueError, match="incomplete paired design"):
        paired_contrasts(example().iloc[:-1])


def test_duplicate_branch_is_rejected():
    frame = example()
    with pytest.raises(ValueError, match="duplicate branches"):
        paired_contrasts(pd.concat([frame, frame.iloc[:1]]))


def test_invalid_original_rate_is_rejected():
    with pytest.raises(ValueError, match="positive original rate"):
        intervention({"k_CD8_T_vac_pro": 0}, .5)
