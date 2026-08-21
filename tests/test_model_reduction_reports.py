"""Integrity checks for committed paper-model reduction evidence."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "paper/c05-ablation.json"
STRUCTURAL_REPORT = ROOT / "paper/c05-structural-audit.json"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def test_c05_report_is_posterior_independent_and_complete():
    report = json.loads(REPORT.read_text())
    assert report["cut_id"] == "C05"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 128
    assert len(report["design"]["accepted_candidate_indices"]) == 128
    assert len(report["results"]["readout_effects"]["per_target"]) == 48


def test_c05_report_inputs_are_current():
    report = json.loads(REPORT.read_text())
    prior = ROOT / "artifacts/rockfish-mirror-2026-08/prior/prior.npz"
    expected = {
        "rows_sha256": ROOT / "artifacts/rockfish-mirror-2026-08/problem/rows.csv",
        "readouts_sha256":
            ROOT / "artifacts/rockfish-mirror-2026-08/corpus/readouts.json",
        "cohorts_sha256": ROOT / "corpus/cohorts.yaml",
        "observables_sha256": ROOT / "campaign/generated/observables.py",
    }
    if not prior.exists() or any(not path.exists() for path in expected.values()):
        pytest.skip("the gitignored Rockfish artifact mirror is not installed")
    assert report["design"]["prior_sha256"] == _sha256(prior)
    for key, path in expected.items():
        assert report["inputs"][key] == _sha256(path)


def test_c05_passes_prespecified_materiality_contract():
    result = json.loads(REPORT.read_text())["results"]
    assert result["readout_effects"]["passes_contract"]
    assert result["solver"]["passes_contract"]
    assert all(v["passes_5pct_p95"]
               for v in result["tumour_trajectory"].values())
    assert all(v["passes_5pct"] for contrast in result["arm_contrasts"].values()
               for v in contrast.values())
    assert result["decision_contract"]["passes_all"]


def test_c05_structural_report_uses_frozen_cohort_and_actual_cut():
    functional = json.loads(REPORT.read_text())
    structural = json.loads(STRUCTURAL_REPORT.read_text())
    assert structural["cut_id"] == "C05"
    assert structural["posterior_used"] is False
    assert (structural["design"]["accepted_candidate_indices"]
            == functional["design"]["accepted_candidate_indices"])
    assert structural["structural_delta"] == {
        "simbiology_species": -1,
        "simbiology_reactions": -4,
        "simbiology_parameters": -6,
        "removed_natural_parameters": [
            "k_CCL5_sec", "k_CCL5_deg", "CCL5_50_Treg",
            "k_CCR5_Treg_rec", "k_CCL5_sec_iCAF",
        ],
    }


def test_c05_structural_cut_passes_materiality_contract():
    result = json.loads(STRUCTURAL_REPORT.read_text())["results"]
    assert result["readout_effects"]["passes_contract"]
    assert result["solver"]["passes_contract"]
    assert not result["solver"]["ablated_failures"]
    assert all(v["passes_5pct_p95"]
               for v in result["tumour_trajectory"].values())
    assert all(v["passes_5pct"] for contrast in result["arm_contrasts"].values()
               for v in contrast.values())
    assert result["decision_contract"]["passes_all"]
