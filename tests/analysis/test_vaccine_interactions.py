"""Scientific checks for pairing and effect-scale interpretation."""
import numpy as np
import pandas as pd
import pytest

from paper.analysis.confirmation.summarize_vaccine_interactions import (
    BASELINE, MEASURES, paired_interactions, summarize_population,
)


def effects(original, changed, original_counts=None, changed_counts=None):
    rows = []
    for comparison, values, counts in [
        (BASELINE, original, original_counts),
        ('shift:gvax_vs_shift:cy_only', changed, changed_counts),
    ]:
        for patient, value in enumerate(values):
            row = dict(population_id=0, sample_index=patient, day=90, comparison=comparison)
            row.update({measure: 0. for measure in MEASURES})
            row['cancer_cells_change_pct'] = value
            row['cancer_cells_difference'] = counts[patient] if counts is not None else value
            rows.append(row)
    return pd.DataFrame(rows)


def test_change_is_calculated_within_patients_before_medians():
    paired = paired_interactions(effects([-9., -8., 0.], [-8., -100., -1.]), ['shift'])
    result = summarize_population(paired).query("measure == 'cancer_cells_change_pct'").iloc[0]
    assert result.median_paired_change == -1.
    assert result.intervention_vaccine_median - result.original_vaccine_median == 0.


def test_relative_and_additive_interactions_can_have_opposite_directions():
    # Original: Cy=100, GVAX=50. Changed: Cy=10, GVAX=1.
    paired = paired_interactions(effects([-50.], [-90.], [-50.], [-9.]), ['shift'])
    assert paired.query("measure == 'cancer_cells_change_pct'").change_in_vaccine_effect.item() == -40.
    assert paired.query("measure == 'cancer_cells_difference'").change_in_vaccine_effect.item() == 41.


def test_different_patient_cohorts_are_rejected():
    frame = effects([-2., -3.], [-4.])
    with pytest.raises(ValueError, match='different patients'):
        paired_interactions(frame, ['shift'])


def test_undefined_percentage_requires_both_matched_effects_defined():
    paired = paired_interactions(effects([-2., np.nan, -3.], [-4., -5., np.nan]), ['shift'])
    result = summarize_population(paired).query("measure == 'cancer_cells_change_pct'").iloc[0]
    assert result.n_patients == 3
    assert result.n_defined == 1
    assert result.median_paired_change == -2.
