import numpy as np
import pandas as pd
import yaml

from campaign.generated import observables
from reduce.reduce_exact_treatment import endpoint_columns
from scripts.build_exact_treatment_pool import natural_parameters
from reduce.submit import PAPER_SCENARIO_OVERRIDES


def test_natural_parameters_respects_log_and_bounded_margins():
    latent = np.array(
        [
            [0.0, 0.0],
            [np.log(2.0), np.log(0.8 / 0.2)],
        ]
    )
    natural = natural_parameters(latent, np.array([False, True]))
    assert np.allclose(natural, [[1.0, 0.5], [2.0, 0.8]])


def test_exact_endpoint_reduction_uses_model_aggregate_definitions():
    frame = pd.DataFrame(
        {
            f"sp:{state}@21": np.array([1.0, 2.0])
            for state in observables.STATES
        }
    )
    endpoint = endpoint_columns(frame, 21.0)

    assert np.allclose(endpoint["cd8_treg_ratio"], 3.0)
    assert np.allclose(endpoint["progenitor_exhausted_fraction_of_cd8"], 1 / 3)
    assert np.allclose(endpoint["terminally_exhausted_fraction_of_cd8"], 1 / 3)
    assert np.allclose(endpoint["m1_m2_ratio"], 1.0)
    assert np.allclose(endpoint["mature_cdc_fraction"], 0.5)
    assert np.allclose(endpoint["icaf_fraction_of_caf"], 1 / 3)
    assert np.isfinite(np.column_stack(tuple(endpoint.values()))).all()


def test_exact_untreated_scenario_stops_at_paired_endpoint():
    path = PAPER_SCENARIO_OVERRIDES["clinical_progression"]
    scenario = yaml.safe_load(path.read_text())
    assert scenario["sim_config"]["stop_time"] == 21
    assert scenario["dosing"]["drugs"] == []
