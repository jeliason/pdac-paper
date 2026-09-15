"""Check live prior names against the model's XML and generated structure."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from qsp_codegen.sync_checks import check_priors_csv_names_in_param_xml

from scripts.model_root import require

REPO_ROOT = Path(__file__).resolve().parent.parent
LIVE_PRIORS = REPO_ROOT / "parameters/pdac_priors.csv"

def test_live_priors_covered_by_cpp_xml():
    """Every name in parameters/pdac_priors.csv must render into the C++ XML."""
    ok, msg = check_priors_csv_names_in_param_xml(
        priors_csv=LIVE_PRIORS,
        param_xml=require("resources/cpp/param_all.xml"),
    )
    assert ok, msg


def test_live_priors_known_to_model_structure():
    """Every prior name must be a parameter in the auto-generated model structure.

    ``model_structure.json`` is emitted by ``qsp-export-model`` from the live
    MATLAB model. A prior that isn't in the structure's parameter list is
    either a stale row (deleted from the model but still in the CSV) or
    the structure hasn't been regenerated since the model last changed —
    both surface as silent simulator errors downstream.
    """
    live = set(pd.read_csv(LIVE_PRIORS)["name"])
    struct = json.loads(require("model_structure.json").read_text())
    model_param_names = {p["name"] for p in struct["parameters"]}
    missing = sorted(live - model_param_names)
    assert not missing, (
        f"{len(missing)} prior(s) missing from model_structure.json "
        f"parameters: {missing[:10]}. Run `make model-structure` after "
        f"editing the MATLAB model."
    )
