import numpy as np
import pandas as pd

from paper.figures.exact_treatment_analysis import (
    ARM_SCENARIOS,
    ENDPOINTS,
    convergence_record,
    summarize_population_prefix,
)


def synthetic_exact_frame() -> pd.DataFrame:
    rows = []
    for population_id in range(2):
        for patient_id in range(4):
            row = {
                "population_id": population_id,
                "patient_id": patient_id,
                "sample_index": 4 * population_id + patient_id,
            }
            untreated = 1.0 + population_id + patient_id
            for arm, multiplier in (("untreated", 1.0), ("gvax", 2.0), ("nivo", 4.0)):
                row[f"status__{arm}"] = 0
                for endpoint in ENDPOINTS:
                    row[f"{endpoint}__{arm}"] = untreated * multiplier
            rows.append(row)
    return pd.DataFrame(rows)


def test_exact_prefix_preserves_pairing_and_both_contrasts():
    summary = summarize_population_prefix(synthetic_exact_frame(), 4)
    assert set(summary["endpoints"]["cd8_fraction"]) == set(ARM_SCENARIOS)
    assert np.allclose(summary["contrast_quantiles"]["gvax_vs_untreated"], 1.0)
    assert np.allclose(summary["contrast_quantiles"]["nivo_vs_gvax"], 1.0)
    favorable = summary["response_categories"]["gvax_vs_untreated"]["20pct"][:, 2]
    assert np.allclose(favorable, 1.0)


def test_exact_prefix_uses_common_complete_patients():
    frame = synthetic_exact_frame()
    frame.loc[
        (frame["population_id"] == 0) & (frame["patient_id"] == 1),
        "status__nivo",
    ] = 1
    summary = summarize_population_prefix(frame, 2)
    counts = summary["endpoint_complete_counts"]["cd8_fraction"]
    assert np.array_equal(counts, [1, 2])


def test_convergence_record_is_json_ready():
    frame = synthetic_exact_frame()
    record = convergence_record(
        {
            2: summarize_population_prefix(frame, 2),
            4: summarize_population_prefix(frame, 4),
        }
    )
    assert record["4"]["contrast_patient_median"]["nivo_vs_gvax"] == 1.0
    assert isinstance(
        record["2"]["minimum_complete_patients"]["tumor_volume_ml"], int
    )
