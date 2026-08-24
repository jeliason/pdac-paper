"""Integrity checks for committed paper-model reduction evidence."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "paper/c05-ablation.json"
STRUCTURAL_REPORT = ROOT / "paper/c05-structural-audit.json"
C14_REPORT = ROOT / "paper/c14-nominal-check.json"
C12_REPORT = ROOT / "paper/c12-nominal-check.json"
C06_REPORT = ROOT / "paper/c06-nominal-check.json"
C08_REPORT = ROOT / "paper/c08-nominal-check.json"
C11_REPORT = ROOT / "paper/c11-nominal-check.json"
C13_REPORT = ROOT / "paper/c13-structural-check.json"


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


def test_c05_report_input_provenance_is_intact():
    report = json.loads(REPORT.read_text())
    prior = ROOT / "artifacts/rockfish-mirror-2026-08/prior/prior.npz"
    expected = {
        "rows_sha256": ROOT / "artifacts/rockfish-mirror-2026-08/problem/rows.csv",
        "readouts_sha256":
            ROOT / "artifacts/rockfish-mirror-2026-08/corpus/readouts.json",
    }
    if not prior.exists() or any(not path.exists() for path in expected.values()):
        pytest.skip("the gitignored Rockfish artifact mirror is not installed")
    assert report["design"]["prior_sha256"] == _sha256(prior)
    for key, path in expected.items():
        assert report["inputs"][key] == _sha256(path)
    # The observable closure intentionally changed after C14. The C05 report
    # retains the hash of the historical closure it actually used. C13 also
    # removed the three Heumann cohorts, so its cohort-registry hash is
    # historical for the same reason.
    assert len(report["inputs"]["observables_sha256"]) == 64
    assert len(report["inputs"]["cohorts_sha256"]) == 64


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


def test_c14_is_a_ten_simulation_nominal_dependency_check():
    report = json.loads(C14_REPORT.read_text())
    assert report["schema"] == "pdac-model-cut-nominal-check-v1"
    assert report["cut_id"] == "C14"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 1
    assert report["design"]["simulation_count"] == 10
    assert set(report["ablations"]) == {"whole_c14_branch"}
    assert set(report["ablations"]["whole_c14_branch"]["overrides"]) == {
        "k_NK_rec", "k_CXCR3_NK_rec", "k_NK_kill", "k_IFNg_NK_sec",
        "k_XCL1_NK", "Emax_XCL1", "k_CXCR3_rec", "k_CXCR3_Th_rec",
    }


def test_c14_records_hidden_dependencies_as_refit_criteria():
    result = json.loads(C14_REPORT.read_text())["ablations"]["whole_c14_branch"]
    inclusive = result["all_targets"]
    downstream = result["excluding_direct_nk_target"]
    assert not inclusive["decision_contract"]["passes_all"]
    assert not downstream["decision_contract"]["passes_all"]
    assert inclusive["readout_effects"]["per_target"]["nk_fraction_baseline"][
        "median_abs_observation_sd"] > 5
    assert downstream["readout_effects"]["p95_abs_observation_sd"] > 0.7
    assert all(v["passes_5pct_p95"]
               for v in downstream["tumour_trajectory"].values())
    assert downstream["solver"]["passes_contract"]


def test_c13_is_an_eight_simulation_structural_check():
    report = json.loads(C13_REPORT.read_text())
    assert report["schema"] == "pdac-c13-structural-check-v1"
    assert report["cut_id"] == "C13"
    assert report["posterior_used"] is False
    assert report["design"]["patients"] == 1
    assert report["design"]["simulation_count"] == 8
    assert len(report["design"]["arms"]) == 4
    assert report["structural_delta"]["simbiology_species"] == -7
    assert report["structural_delta"]["simbiology_reactions"] == -17
    assert report["structural_delta"]["simbiology_parameters"] == -37
    assert report["structural_delta"]["natural_sampled_parameters"] == -19


def test_c13_records_small_retained_arm_dependencies_for_refit():
    report = json.loads(C13_REPORT.read_text())
    assert "updated-sampler refit" in report["interpretation"]
    assert report["summary"]["median_focus_endpoint_relative_change"] < 0.01
    assert report["summary"]["max_focus_endpoint_relative_change"] < 0.05
    assert set(report["comparisons"]) == set(report["design"]["arms"])


def test_c12_is_a_ten_simulation_nominal_merge_check():
    report = json.loads(C12_REPORT.read_text())
    assert report["schema"] == "pdac-model-cut-nominal-merge-v1"
    assert report["cut_id"] == "C12"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 1
    assert report["design"]["simulation_count"] == 10
    assert report["merge"]["shared_parameter"] == "f_epitope_spread"
    assert report["merge"]["shared_value"] == pytest.approx((4 * 6) ** 0.5)
    assert set(report["merge"]["retired_parameters"]) == {
        "f_epitope_spread_CD4", "f_epitope_spread_CD8",
    }


def test_c12_records_treatment_changes_as_refit_criteria():
    comparison = json.loads(C12_REPORT.read_text())["comparison"]
    assert not comparison["decision_contract"]["passes_all"]
    assert comparison["tumour_trajectory"]["day_90"][
        "max_abs_relative_change"] == 0
    assert comparison["tumour_trajectory"]["day_365"][
        "max_abs_relative_change"] == 0
    assert not comparison["arm_contrasts"]["GVAX_minus_baseline"]["CD4"][
        "passes_5pct"]
    assert not comparison["arm_contrasts"]["GVAX_minus_baseline"]["Treg"][
        "passes_5pct"]
    assert comparison["solver"]["passes_contract"]


def test_c06_is_a_ten_simulation_nominal_redesign_check():
    report = json.loads(C06_REPORT.read_text())
    assert report["schema"] == "pdac-model-cut-nominal-redesign-v1"
    assert report["cut_id"] == "C06"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 1
    assert report["design"]["simulation_count"] == 10
    assert report["redesign"]["shared_parameter"] == "k_apCAF_iTreg"
    assert set(report["redesign"]["retired_parameters"]) == {
        "k_apCAF_Treg", "k_P1_up_apCAF", "K_apCAF_Treg",
    }
    assert report["redesign"]["structural_delta"] == {
        "simbiology_species": 0,
        "simbiology_reactions": -2,
        "simbiology_parameters": -2,
        "natural_sampled_parameters": -3,
    }


def test_c06_nominal_redesign_passes_but_still_requires_refit():
    report = json.loads(C06_REPORT.read_text())
    comparison = report["comparison"]
    assert "updated-sampler refit" in report["interpretation"]
    assert comparison["decision_contract"]["passes_all"]
    assert comparison["solver"]["passes_contract"]
    assert comparison["readout_effects"]["p95_abs_observation_sd"] < 0.25
    assert all(v["passes_5pct_p95"]
               for v in comparison["tumour_trajectory"].values())
    assert all(v["passes_5pct"]
               for contrast in comparison["arm_contrasts"].values()
               for v in contrast.values())


def test_c08_is_a_ten_simulation_basal_preserving_edge_check():
    report = json.loads(C08_REPORT.read_text())
    assert report["schema"] == "pdac-model-cut-nominal-check-v1"
    assert report["cut_id"] == "C08"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 1
    assert report["design"]["simulation_count"] == 10
    assert report["intervention"]["alpha_PD1_costim"] == 0
    assert report["intervention"]["N_div_costim"] == pytest.approx(1.5105)
    assert "Fix basal costimulation" in report["intervention"]["rationale"]
    assert report["structural_change"] == {
        "retired_parameter": "alpha_PD1_costim",
        "absorber": "N_div_costim",
        "absorber_old_value": 3.0,
        "absorber_new_value": 1.5105,
        "simbiology_species": 0,
        "simbiology_reactions": 0,
        "simbiology_parameters": -1,
        "natural_sampled_parameters": -1,
    }


def test_c08_records_nivolumab_contrasts_as_refit_criteria():
    comparison = json.loads(C08_REPORT.read_text())["comparison"]
    assert not comparison["decision_contract"]["passes_all"]
    assert comparison["tumour_trajectory"]["day_90"][
        "max_abs_relative_change"] < 0.01
    assert comparison["tumour_trajectory"]["day_365"][
        "max_abs_relative_change"] < 0.01
    nivo = comparison["arm_contrasts"]["GVAX_nivo_minus_GVAX"]
    assert nivo["CD4"]["sign_changed"]
    assert nivo["CD8"]["relative_change"] > 0.60
    assert nivo["Treg"]["relative_change"] > 0.99
    assert comparison["solver"]["passes_contract"]


def test_c11_is_a_ten_simulation_source_collapse_check():
    report = json.loads(C11_REPORT.read_text())
    assert report["schema"] == "pdac-model-cut-nominal-source-collapse-v1"
    assert report["cut_id"] == "C11"
    assert report["posterior_used"] is False
    assert report["design"]["accepted_count"] == 1
    assert report["design"]["simulation_count"] == 10
    assert report["collapse"]["effective_rate"] == pytest.approx(
        1.1036219418946422e-9
    )
    assert set(report["collapse"]["retired_parameters"]) == {
        "k_IL6_sec_C", "k_IL6_sec_TAM",
    }
    assert report["collapse"]["structural_delta"] == {
        "simbiology_species": 0,
        "simbiology_reactions": -2,
        "simbiology_parameters": -2,
        "natural_sampled_parameters": -2,
    }


def test_c11_collapse_is_materially_neutral_despite_near_zero_contrast():
    comparison = json.loads(C11_REPORT.read_text())["comparison"]
    assert comparison["readout_effects"]["passes_contract"]
    assert comparison["readout_effects"]["p95_abs_observation_sd"] < 0.01
    assert all(v["passes_5pct_p95"]
               for v in comparison["tumour_trajectory"].values())
    assert comparison["solver"]["passes_contract"]

    # The sole formal failure is a relative change on an almost-zero Treg
    # contrast; direct Treg readouts and every other contrast remain stable.
    treg = comparison["arm_contrasts"]["GVAX_nivo_minus_GVAX"]["Treg"]
    assert treg["relative_change"] > 0.40
    assert abs(treg["full"]) < 1e5
    assert not treg["passes_5pct"]
    assert all(
        value["passes_5pct"]
        for contrast_name, contrast in comparison["arm_contrasts"].items()
        for readout, value in contrast.items()
        if (contrast_name, readout) != ("GVAX_nivo_minus_GVAX", "Treg")
    )
