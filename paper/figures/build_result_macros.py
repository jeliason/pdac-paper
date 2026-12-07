#!/usr/bin/env python3
"""Generate validated LaTeX macros from manuscript analysis records.

This is the final machine-readable-to-manuscript link.  The figure builders
remain responsible for scientific calculations; this script validates that
their records belong to the released fit and formats the reported values once.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
OUTPUT = PAPER / "generated" / "results_macros.tex"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, object]:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def tex_escape(value: object) -> str:
    return str(value).replace("_", r"\_")


def make_macros(model_root: Path, recorded_source_root: Path | None = None) -> str:
    if recorded_source_root is not None:
        recorded_source_root = recorded_source_root.resolve()
    evidence_path = PAPER / "evidence_numbers.json"
    posterior_path = PAPER / "numbers.json"
    exact_path = PAPER / "exact_treatment_numbers.json"
    baseline_response_path = PAPER / "analysis" / "baseline_response_summary.json"
    cy_sensitivity_path = PAPER / "analysis" / "cy_only_sensitivity_summary.json"
    release_path = PAPER / "posterior_status.json"
    evidence = load_json(evidence_path)
    posterior = load_json(posterior_path)
    exact = load_json(exact_path)
    baseline_response = load_json(baseline_response_path)
    cy_sensitivity = load_json(cy_sensitivity_path)
    release = load_json(release_path)

    require(release["status"] == "ready", "posterior release is not ready")
    require(posterior["valid_for_inference"] is True, "posterior results are not valid")
    fit_tag = release["fit_tag"]
    require(posterior["fit_tag"] == fit_tag, "posterior numbers use another fit")
    require(
        exact["posterior_release"]["fit_tag"] == fit_tag,
        "exact-treatment numbers use another fit",
    )
    require(
        baseline_response["provenance"]["pool_meta"]["fit_tag"] == fit_tag,
        "baseline-response analysis uses another fit",
    )
    require(
        baseline_response["provenance"]["patient_index_sha256"]
        == exact["provenance"]["patient_index_sha256"],
        "baseline-response analysis uses another patient index",
    )
    require(
        baseline_response["provenance"]["reduction_summary_sha256"]
        == exact["provenance"]["reduction_summary_sha256"],
        "baseline-response analysis uses another exact-treatment reduction",
    )
    selection_path = ROOT / cy_sensitivity["provenance"]["selection_record"]
    cy_summary_csv_path = ROOT / cy_sensitivity["provenance"]["summary_csv"]
    require(
        sha256(selection_path) == cy_sensitivity["provenance"]["selection_record_sha256"],
        "longitudinal display selection record hash mismatch",
    )
    require(
        sha256(cy_summary_csv_path) == cy_sensitivity["provenance"]["summary_csv_sha256"],
        "cyclophosphamide-only summary table hash mismatch",
    )
    selection = load_json(selection_path)
    gvax_path = PAPER / "analysis/gvax_proliferation_summary.json"
    gvax = load_json(gvax_path)
    gvax_endpoints_path = PAPER / "analysis/gvax_proliferation_endpoints.csv"
    gvax_script_path = PAPER / "analysis/gvax_proliferation_sensitivity.py"
    gvax_runner_path = PAPER / "analysis/native/run_pex_counterfactuals.py"
    if recorded_source_root is not None:
        # Validate the exact source used for historical results, not a later
        # relocated/edited implementation. All recorded hashes still must match.
        gvax_script_path = recorded_source_root / "paper/analysis/gvax_proliferation_sensitivity.py"
        gvax_runner_path = recorded_source_root / "paper/analysis/run_pex_counterfactuals.py"
    require(gvax["manifest"]["selection_sha256"] == sha256(selection_path),
            "GVAX proliferation sensitivity uses another patient selection")
    require(gvax["endpoints_sha256"] == sha256(gvax_endpoints_path),
            "GVAX proliferation endpoints hash mismatch")
    require(gvax["manifest"]["script_sha256"] == sha256(gvax_script_path),
            "GVAX proliferation script has changed since the recorded run")
    require(gvax["manifest"]["shared_runner_sha256"] == sha256(gvax_runner_path),
            "GVAX proliferation shared runner has changed since the recorded run")
    require(gvax["population_id"] == selection["population_id"]
            and gvax["n_patients"] == selection["n_requested"]
            and gvax["n_successful_branches"] == 6 * gvax["n_patients"],
            "GVAX proliferation sensitivity is not the complete selected design")
    require(gvax["validation"]["maximum_original_relative_error"] < 1e-8
            and gvax["validation"]["maximum_cy_only_relative_change"] < 1e-8,
            "GVAX proliferation reproduction or vaccine-absent control failed")

    require(
        selection["source_patient_index_sha256"]
        == exact["provenance"]["patient_index_sha256"],
        "longitudinal display uses another patient index",
    )
    require(
        cy_sensitivity["population_id"] == selection["population_id"],
        "cyclophosphamide sensitivity and selection population differ",
    )
    require(
        posterior["treatment_analysis"]["sha256"] == sha256(exact_path),
        "numbers.json does not reference the current exact-treatment record",
    )
    exact_source = exact["provenance"]["pool_meta"]["source"]
    require(
        posterior["source"]["pdac_numpy_sha256"]
        == exact_source["posterior_reconstruction_code"]["sha256"],
        "posterior and exact-treatment analyses used different reconstruction code",
    )
    for artifact_name, expected_hash in release["artifact_hashes"].items():
        require(
            exact_source["posterior_artifacts"].get(artifact_name) == expected_hash,
            f"exact-treatment analysis used another {artifact_name}",
        )
    require(
        evidence["whole_model"]["statistics"]
        == posterior["posterior_predictive_coverage_90pct"]["overall"]["total"],
        "evidence and posterior-predictive statistic counts differ",
    )

    summary_name = f"posterior_{fit_tag.removesuffix('_slim')}_summary.json"
    output_diagnostics_name = f"posterior_{fit_tag}_output_diagnostics.json"
    summary_path = ROOT / "artifacts" / summary_name
    output_diagnostics_path = ROOT / "artifacts" / output_diagnostics_name
    for path in (summary_path, output_diagnostics_path):
        require(path.exists(), f"missing fit diagnostic artifact: {path}")
        expected_hash = release["artifact_hashes"].get(path.name)
        require(expected_hash is not None, f"release does not hash {path.name}")
        require(sha256(path) == expected_hash, f"hash mismatch for {path.name}")
    diagnostics = load_json(summary_path)
    output_diagnostics = load_json(output_diagnostics_path)
    require(
        diagnostics["tag"] == fit_tag.removesuffix("_slim"),
        "parameter diagnostics use another fit",
    )
    require(output_diagnostics["tag"] == fit_tag, "output diagnostics use another fit")

    model_path = model_root / "model_structure.json"
    require(model_path.exists(), f"missing model structure: {model_path}")
    model = load_json(model_path)
    basis_path = ROOT / "artifacts" / "reduction_basis.npz"
    prior_path = ROOT / "artifacts" / "prior.npz"
    with np.load(basis_path, allow_pickle=False) as basis:
        retained_centers = int(basis["K_mu"])
        retained_widths = int(basis["K_w"])
        require(basis["J"].shape[0] == evidence["whole_model"]["statistics"],
                "reduction basis and evidence record differ")
    with np.load(prior_path, allow_pickle=False) as prior:
        varied_parameters = len(prior["names"])
    require(
        varied_parameters == evidence["population_prior"]["varied_parameters"],
        "fit prior and canonical prior table have different dimensions",
    )

    macros: list[tuple[str, str]] = []

    def add(name: str, value: object, fmt: str | None = None) -> None:
        if fmt is None:
            rendered = str(value)
        elif fmt == "comma":
            rendered = f"{int(value):,}"
        elif fmt.startswith("pct"):
            digits = int(fmt[3:])
            rendered = f"{100 * float(value):.{digits}f}"
        else:
            rendered = format(float(value), fmt)
        macros.append((name, rendered))

    whole = evidence["whole_model"]
    scenarios = evidence["scenarios"]
    add("FitTag", rf"\texttt{{{tex_escape(fit_tag)}}}")
    add("ModelSpecies", len(model["species"]))
    add("ModelReactions", len(model["reactions"]))
    add("ModelCompartments", len(model["compartments"]))
    add("ModelParameters", len(model["parameters"]))
    add("CalibrationTargets", whole["targets"])
    add("CalibrationStatistics", whole["statistics"])
    add("CalibrationCohorts", whole["cohorts"])
    add("CalibrationStudies", whole["sources"])
    add("CalibrationScenarios", whole["scenarios"])
    for prefix, key in (
        ("Baseline", "baseline_no_treatment"),
        ("Progression", "clinical_progression"),
        ("Gvax", "gvax_neoadjuvant"),
        ("Combination", "gvax_nivo_neoadjuvant"),
    ):
        add(f"{prefix}Targets", scenarios[key]["targets"])
        add(f"{prefix}Statistics", scenarios[key]["statistics"])
        add(f"{prefix}Cohorts", scenarios[key]["cohorts"])
    for name, key in (
        ("FractionTargets", "fraction"), ("DensityTargets", "density"),
        ("ConcentrationTargets", "concentration"), ("RatioTargets", "ratio"),
        ("GrowthTargets", "rate"),
    ):
        add(name, evidence["quantity_targets"][key])
    for name, key in (
        ("MihcTargets", "mihc"), ("FlowTargets", "flow_cytometry"),
        ("ImmunoassayTargets", "multiplex_immunoassay"),
        ("MifTargets", "mif"), ("ImagingTargets", "imaging"),
        ("HistopathologyTargets", "digital_histopathology"),
        ("MultiphotonTargets", "multiphoton_microscopy"),
    ):
        add(name, evidence["assay_targets"][key])
    add("QuantileStatisticRows", evidence["statistic_rows"]["quantile"])
    add("MeanStatisticRows", evidence["statistic_rows"]["mean"])
    add("SeStatisticRows", evidence["statistic_rows"]["se"])
    add("SdStatisticRows", evidence["statistic_rows"]["sd"])
    add("IqrStatisticRows", evidence["statistic_rows"]["iqr"])
    for name, key in (
        ("LogitScaleRows", "logit"), ("AsinhScaleRows", "asinh"),
        ("LogScaleRows", "log"), ("RawScaleRows", "raw"),
    ):
        add(name, evidence["comparison_scales"].get(key, 0))
    add("VariedParameters", varied_parameters)
    add("SubmodelEvidenceTargets", evidence["submodel_priors"]["evidence_targets"])
    add("SubmodelTargets", evidence["submodel_priors"]["targets"])
    add("SubmodelPrimaryRecords", evidence["submodel_priors"]["primary_records"])
    add("SubmodelObservationTerms", evidence["submodel_priors"]["observation_terms"])
    add("SubmodelDirectParameters", evidence["submodel_priors"]["direct_parameters"])
    add("SubmodelInferenceComponents", evidence["submodel_priors"]["inference_components"])
    add("SubmodelPriorMarginals", evidence["submodel_priors"]["marginals"])
    add("SubmodelQuantileGridPoints", evidence["submodel_priors"]["quantile_grid_points"])
    add("SubmodelCopulaParameters", evidence["submodel_priors"]["copula_parameters"])
    add("SubmodelCopulaBlocks", evidence["submodel_priors"]["copula_blocks"])
    add("RetainedCenterDirections", retained_centers)
    add("RetainedWidthDirections", retained_widths)

    ppc = posterior["posterior_predictive_coverage_90pct"]
    evaluation = posterior["posterior_evaluation"]
    add("PosteriorEnsembles", evaluation["chains"])
    add("PosteriorDrawsPerEnsemble", evaluation["draws_per_chain"])
    add("PosteriorPopulationDraws", evaluation["chains"] * evaluation["draws_per_chain"])
    add("PosteriorCandidatePatients", evaluation["population_size_per_draw"], "comma")
    for prefix, key in (
        ("Overall", "overall"), ("Baseline", "baseline_no_treatment"),
        ("Progression", "clinical_progression"), ("Gvax", "gvax_neoadjuvant"),
        ("Combination", "gvax_nivo_neoadjuvant"),
    ):
        add(f"Ppc{prefix}Covered", ppc[key]["covered"])
        add(f"Ppc{prefix}Total", ppc[key]["total"])
    add("PpcOverallPercent", ppc["overall"]["covered"] / ppc["overall"]["total"], "pct0")
    add("PpcMisses", ppc["overall"]["total"] - ppc["overall"]["covered"])
    add("PpcBaselineMisses", ppc["baseline_no_treatment"]["total"] - ppc["baseline_no_treatment"]["covered"])

    learning = posterior["parameter_learning"]
    add("EstimatedParameters", learning["parameters_estimated"])
    shifts = learning["center_shift_counts"]
    add("CenterShiftLargeCount", shifts["at_least_1_prior_sd"])
    add("CenterShiftMediumCount", shifts["0.5_to_1_prior_sd"])
    add("CenterShiftSmallCount", shifts["less_than_0.5_prior_sd"])
    add("MedianCenterVarianceContraction", learning["median_center_variance_contraction"], ".3f")
    add("MedianWidthVarianceContraction", learning["median_width_variance_contraction"], ".3f")
    add("MedianWidthVarianceContractionPercent", learning["median_width_variance_contraction"], "pct1")
    width = learning["width_factor_across_parameters"]
    add("WidthFactorQFive", width["q05"], ".2f")
    add("WidthFactorMedian", width["median"], ".2f")
    add("WidthFactorQNinetyFive", width["q95"], ".2f")
    center_updates = {row["parameter"]: row for row in learning["top_center_updates"]}
    width_updates = {row["parameter"]: row for row in learning["top_width_updates"]}
    for macro, parameter in (
        ("RhoPexCenterShift", "rho_pex_max"), ("PexDiffCenterShift", "k_pex_diff"),
        ("ExhaustedDeathCenterShift", "k_CD8_exh_death"),
        ("NILTwoCDFourCenterShift", "N_IL2_CD4"), ("VeTCenterShift", "Ve_T"),
        ("TumorGrowthCenterShift", "k_C1_growth"),
        ("CDConeRecruitCenterShift", "cDC1_recruit_target_T"),
        ("NaiveCDEightEgressCenterShift", "q_nCD8_P_out"),
        ("TregCapacityCenterShift", "rho_Treg_max"),
        ("CDCtwoRecruitCenterShift", "cDC2_recruit_target_T"),
        ("TumorCDEightProliferationCenterShift", "k_CD8_T_pro"),
    ):
        add(macro, abs(center_updates[parameter]["standardized_shift"]), ".2f")
    for macro, parameter in (
        ("MacRecruitWidthFactor", "k_Mac_rec"),
        ("NaiveCDEightEgressWidthFactor", "q_nCD8_P_out"),
        ("MtwoPolarizationWidthFactor", "k_M2_pol"),
        ("MonePolarizationWidthFactor", "k_M1_pol"),
    ):
        add(macro, width_updates[parameter]["width_factor_median"], ".2f")

    grouped_shifts = [
        abs(center_updates[name]["standardized_shift"])
        for name in ("q_nCD8_P_out", "rho_Treg_max", "cDC2_recruit_target_T", "k_CD8_T_pro")
    ]
    add("OtherImmuneCenterShiftMin", min(grouped_shifts), ".2f")
    add("OtherImmuneCenterShiftMax", max(grouped_shifts), ".2f")

    baseline = posterior["baseline_patient_quantiles"]
    def b(name: str, feature: str, patient_quantile: str, posterior_quantile: str, fmt: str) -> None:
        add(name, baseline[feature][patient_quantile][posterior_quantile], fmt)
    for name, pq, fmt in (("QTen", "q10", ".3f"), ("Median", "median", ".2f"), ("QNinety", "q90", ".1f")):
        b(f"BaselineCDEightTreg{name}", "CD8/Treg balance", pq, "posterior_median", fmt)
    for name, pq, fmt in (("QTen", "q10", ".5f"), ("Median", "median", ".2f"), ("QNinety", "q90", ".1f")):
        b(f"BaselineCDEightTreg{name}Lower", "CD8/Treg balance", pq, "posterior_q05", fmt)
    for name, pq, fmt in (("QTen", "q10", ".2f"), ("Median", "median", ".2f"), ("QNinety", "q90", ".1f")):
        b(f"BaselineCDEightTreg{name}Upper", "CD8/Treg balance", pq, "posterior_q95", fmt)
    for prefix, feature, digits in (
        ("TerminalExhausted", "Terminally exhausted CD8", 1),
        ("ProgenitorExhausted", "Progenitor-exhausted CD8", 2),
        ("Collagen", "Collagen volume fraction", 1),
        ("ICaf", "iCAF fraction of CAFs", 1),
    ):
        for suffix, pq in (("QTen", "q10"), ("Median", "median"), ("QNinety", "q90")):
            add(f"Baseline{prefix}{suffix}Percent", baseline[feature][pq]["posterior_median"], f"pct{digits}")
    for suffix, pq in (("QTen", "q10"), ("Median", "median"), ("QNinety", "q90")):
        add(f"BaselineMoneMtwo{suffix}", baseline["M1/M2 ratio"][pq]["posterior_median"], ".3g")
    add("BaselineGrowthQTen", baseline["Diameter growth (cm/year)"]["q10"]["posterior_median"], ".2f")
    add("BaselineGrowthQNinety", baseline["Diameter growth (cm/year)"]["q90"]["posterior_median"], ".2f")

    paired = exact["paired_cd8_treg_log2_fold_change"]
    for prefix, key in (("Gvax", "gvax_vs_untreated"), ("Nivo", "nivo_vs_gvax")):
        record = paired[key]
        formats = {"q10": ".3f", "median": ".3f" if prefix == "Gvax" else ".4f", "q90": ".3f"}
        for suffix, pq in (("QTen", "q10"), ("Median", "median"), ("QNinety", "q90")):
            for qsuffix, q in (("Lower", "posterior_q05"), ("", "posterior_median"), ("Upper", "posterior_q95")):
                fmt = formats[pq]
                if prefix == "Nivo" and pq == "median":
                    fmt = ".4f"
                add(f"{prefix}Contrast{suffix}{qsuffix}", record["patient_quantiles"][pq][q], fmt)
        categories = record["response_categories"]["20pct"]
        for label in ("unfavorable", "neutral", "favorable"):
            title = label.title()
            for suffix, q in (("Lower", "posterior_q05"), ("", "posterior_median"), ("Upper", "posterior_q95")):
                add(f"{prefix}{title}Percent{suffix}", categories[label][q], "pct1")
    endpoints = exact["endpoint_patient_quantiles"]
    for arm_name, arm in (("Untreated", "untreated"), ("Gvax", "gvax"), ("Nivo", "nivo")):
        add(
            f"TreatmentTumorVolume{arm_name}Median",
            endpoints["tumor_volume_ml"][arm]["median"]["posterior_median"],
            ".1f",
        )
    tumor_diameter_medians = [
        (6 * endpoints["tumor_volume_ml"][arm]["median"]["posterior_median"] / np.pi) ** (1 / 3)
        for arm in ("untreated", "gvax", "nivo")
    ]
    add("TreatmentTumorDiameterMedianMin", min(tumor_diameter_medians), ".1f")
    add("TreatmentTumorDiameterMedianMax", max(tumor_diameter_medians), ".1f")
    for prefix, endpoint in (("CDEight", "cd8_fraction"), ("Treg", "treg_fraction"), ("ExhaustedCDEight", "exhausted_cd8_fraction")):
        for arm_name, arm in (("Untreated", "untreated"), ("Gvax", "gvax"), ("Nivo", "nivo")):
            add(f"Treatment{prefix}{arm_name}MedianPercent", endpoints[endpoint][arm]["median"]["posterior_median"], "pct3" if prefix == "ExhaustedCDEight" else "pct2")
    counts = exact["analysis_counts"]
    add("ExactSampledRows", counts["sampled_patient_rows"], "comma")
    add("ExactCompleteRows", counts["common_complete_rows"], "comma")
    add("ExactDiagnosisWindowRejections", counts["diagnosis_window_rejections"], "comma")
    add("ExactIntegrationFailureRejections", counts["integration_failure_rejections"], "comma")
    add("ExactNonfiniteRejections", counts["nonfinite_endpoint_rejections"])
    add("ExactDiagnosisWindowRejectionPercent", counts["diagnosis_window_rejections"] / counts["sampled_patient_rows"], "pct0")
    add("ExactIntegrationFailurePercent", counts["integration_failure_rejections"] / counts["sampled_patient_rows"], "pct1")
    add("ExactCompleteMedianPerPopulation", counts["complete_patients_per_population"]["median"], ".0f")
    add("ExactCompleteMinimumPerPopulation", counts["complete_patients_per_population"]["minimum"])
    add("ExactCompleteMaximumPerPopulation", counts["complete_patients_per_population"]["maximum"])
    add("ExactPosteriorPopulations", exact["n_posterior_populations"])
    add("ExactPatientsPerPopulation", exact["population_size_per_draw"])

    def association(
        rows: list[dict[str, object]], outcome: str, feature: str
    ) -> dict[str, object]:
        matches = [
            row
            for row in rows
            if row["outcome"] == outcome and row["feature"] == feature
        ]
        require(
            len(matches) == 1,
            f"expected one baseline-response association for {outcome}/{feature}",
        )
        return matches[0]

    marginal = baseline_response["marginal_associations"]
    adjusted = baseline_response["adjusted_associations"]
    components = baseline_response["component_associations"]
    gvax_outcome = "gvax_cd8_treg_log2_fc"
    for prefix, feature in (
        ("Pex", "progenitor_exhausted_fraction_of_cd8"),
        ("CDEightTreg", "cd8_treg_ratio"),
        ("TerminalExhausted", "terminally_exhausted_fraction_of_cd8"),
        ("MoneMtwo", "m1_m2_ratio"),
    ):
        row = association(marginal, gvax_outcome, feature)
        add(f"BaselineResponse{prefix}GvaxRho", row["median"], ".2f")
        add(f"BaselineResponse{prefix}GvaxRhoLower", row["q05"], ".2f")
        add(f"BaselineResponse{prefix}GvaxRhoUpper", row["q95"], ".2f")
        add(
            f"BaselineResponse{prefix}GvaxDirectionPercent",
            row["sign_consistency"],
            "pct0",
        )
    pex_adjusted_gvax = association(
        adjusted, gvax_outcome, "progenitor_exhausted_fraction_of_cd8"
    )
    add("BaselineResponsePexAdjustedGvax", pex_adjusted_gvax["median"], ".2f")
    add("BaselineResponsePexAdjustedGvaxLower", pex_adjusted_gvax["q05"], ".2f")
    add("BaselineResponsePexAdjustedGvaxUpper", pex_adjusted_gvax["q95"], ".2f")
    add(
        "BaselineResponsePexAdjustedGvaxPositivePercent",
        pex_adjusted_gvax["fraction_positive"],
        "pct0",
    )
    pex_cd8 = association(
        components, "gvax_cd8_log2_fc", "progenitor_exhausted_fraction_of_cd8"
    )
    pex_exhausted = association(
        components,
        "gvax_exhausted_log2_fc",
        "progenitor_exhausted_fraction_of_cd8",
    )
    add("BaselineResponsePexGvaxCDEightRho", pex_cd8["median"], ".2f")
    add(
        "BaselineResponsePexGvaxExhaustedCDEightRho",
        pex_exhausted["median"],
        ".2f",
    )
    pex_adjusted_nivo = association(
        adjusted, "nivo_cd8_treg_log2_fc", "progenitor_exhausted_fraction_of_cd8"
    )
    add("BaselineResponsePexAdjustedNivo", pex_adjusted_nivo["median"], ".2f")
    add("BaselineResponsePexAdjustedNivoLower", pex_adjusted_nivo["q05"], ".2f")
    add("BaselineResponsePexAdjustedNivoUpper", pex_adjusted_nivo["q95"], ".2f")
    add(
        "BaselineResponsePexAdjustedNivoPositivePercent",
        pex_adjusted_nivo["fraction_positive"],
        "pct0",
    )
    nivo_twenty = [
        row
        for row in baseline_response["nivolumab_thresholds"]
        if row["threshold_percent"] == 20
    ]
    require(len(nivo_twenty) == 1, "expected one 20-percent nivolumab threshold row")
    add(
        "BaselineResponseNivoTwentyMedianPercent",
        nivo_twenty[0]["median_patient_fraction"],
        "pct0",
    )
    add(
        "BaselineResponseNivoTwentyUpperPercent",
        nivo_twenty[0]["q95_patient_fraction"],
        "pct1",
    )
    add("BaselineResponseNivoThresholdPercent", nivo_twenty[0]["threshold_percent"])
    response_counts = baseline_response["analysis_counts"]
    add(
        "BaselineResponseCompleteAssignments",
        response_counts["complete_patient_assignments"],
        "comma",
    )
    add("BaselineResponsePosteriorPopulations", response_counts["posterior_populations"])
    add("BaselineResponseCandidateFeatures", response_counts["candidate_baseline_features"])

    add("TrajectoryDisplayPatients", cy_sensitivity["n_patients"])
    add("TrajectoryDisplayPatientsPerThird", cy_sensitivity["n_per_displayed_third"])
    add("TrajectoryOutputCadenceHours", cy_sensitivity["output_cadence_hours"])
    add("TrajectoryCyclophosphamideDoseMg", cy_sensitivity["cyclophosphamide_dose_mg"], ".0f")
    add("TrajectoryCyclophosphamideDay", cy_sensitivity["cyclophosphamide_day"], ".0f")
    add("TrajectoryGvaxDay", cy_sensitivity["gvax_day"], ".0f")
    add("TrajectoryEndpointDay", cy_sensitivity["endpoint_day"], ".0f")
    main_display = cy_sensitivity["main_display_day21"]
    add(
        "TrajectoryGvaxCyLowerPexThirdMedian",
        main_display["lower_pex_third_median_log2_fold_change"],
        ".2f",
    )
    add(
        "TrajectoryGvaxCyUpperPexThirdMedian",
        main_display["upper_pex_third_median_log2_fold_change"],
        ".2f",
    )
    cy = cy_sensitivity["cy_only_sensitivity"]
    add("CyOnlyDaySevenMedian", cy["day7"]["cy_vs_untreated_median_log2_fold_change"], ".3f")
    add("GvaxIncrementDaySevenMedian", cy["day7"]["gvax_increment_vs_cy_median_log2_fold_change"], ".4f")
    add("CyOnlyDayTwentyOneMedian", cy["day21"]["cy_vs_untreated_median_log2_fold_change"], ".3f")
    add("GvaxIncrementDayTwentyOneMedian", cy["day21"]["gvax_increment_vs_cy_median_log2_fold_change"], ".3f")
    add("GvaxIncrementLowerPexThirdMedian", cy["day21"]["gvax_increment_lower_pex_third_median_log2_fold_change"], ".3f")
    add("GvaxIncrementUpperPexThirdMedian", cy["day21"]["gvax_increment_upper_pex_third_median_log2_fold_change"], ".3f")
    add("GvaxIncrementBaselinePexRho", cy["day21"]["gvax_increment_baseline_pex_spearman_rho"], ".2f")
    add("GvaxIncrementCDEightBaselinePexRho", cy["day21"]["gvax_increment_cd8_fraction_baseline_pex_spearman_rho"], ".2f")

    add("GvaxProliferationPatients", gvax["n_patients"])
    add("GvaxProliferationBranches", gvax["n_successful_branches"])
    half, double = gvax["cases"]["half"], gvax["cases"]["double"]
    add("GvaxProliferationHalfBalanceReduction", -half["vaccine_balance_log2_interaction"]["median"], ".3f")
    add("GvaxProliferationDoubleBalanceIncrease", double["vaccine_balance_log2_interaction"]["median"], ".3f")
    add("GvaxProliferationHalfCountReduction", -half["vaccine_total_cd8_difference_interaction"]["median"] / 1e6, ".1f")
    add("GvaxProliferationDoubleCountIncrease", double["vaccine_total_cd8_difference_interaction"]["median"] / 1e6, ".1f")

    external = posterior["external_sivakumar_assessment"]
    add("ExternalDigitizedPairs", external["digitized_paired_points"])
    metrics = external["density_metrics"]
    external_specs = (
        ("ExternalCDEightMean", "CD8_mean"), ("ExternalCDEightSD", "CD8_SD"),
        ("ExternalCDEightMedian", "CD8_median"), ("ExternalCDOneSixThreeQOne", "CD163_q25"),
        ("ExternalCDOneSixThreeMedian", "CD163_median"), ("ExternalCDOneSixThreeQThree", "CD163_q75"),
    )
    for prefix, key in external_specs:
        add(f"{prefix}Observed", metrics[key]["observed"], ".0f")
        add(f"{prefix}Lower", metrics[key]["posterior_q05"], ".1f" if key == "CD8_median" else ".0f")
        add(f"{prefix}Predicted", metrics[key]["posterior_median"], ".0f")
        add(f"{prefix}Upper", metrics[key]["posterior_q95"], ",.0f")
    tam = external["total_TAM_sensitivity_for_CD163"]
    for suffix, key in (("QOne", "q25"), ("Median", "median"), ("QThree", "q75")):
        add(f"ExternalTotalTam{suffix}Predicted", tam[key]["posterior_median"], ".0f")
    correlation = external["log_density_correlation"]
    add("ExternalCorrelationObserved", correlation["observed"], ".3f")
    add("ExternalCorrelationLower", correlation["posterior_q05"], ".3f")
    add("ExternalCorrelationPredicted", correlation["posterior_median"], ".3f")
    add("ExternalCorrelationUpper", correlation["posterior_q95"], ".3f")

    add("FitWalkersPerEnsemble", diagnostics["walkers_per_ensemble"])
    add("FitDrawsPerWalker", diagnostics["draws_per_walker"], "comma")
    add("FitMeanAcceptance", diagnostics["mean_acceptance"], ".3f")
    add("FitMaxRhat", diagnostics["maximum_ensemble_summary_rhat"], ".3f")
    add("FitMaxMeanRangeSD", diagnostics["maximum_run_mean_range_sd"], ".2f")
    add("FitMaxMeanMcseSD", diagnostics["maximum_mean_mcse_pooled_sd"], ".3f")
    add("FitWorstAutocorrelationTime", max(diagnostics["per_ensemble_maximum_tau"]), ",.0f")
    add("FitMinimumEffectiveIterations", diagnostics["minimum_total_effective_ensemble_iterations"], ".0f")
    add("OutputDiagnosticDrawsPerEnsemble", output_diagnostics["evaluated_draws_per_ensemble"])
    add("OutputMaxRhat", output_diagnostics["maximum_output_rhat"], ".3f")
    add("OutputMaxMeanRangeSD", output_diagnostics["maximum_output_mean_range_sd"], ".2f")
    add("OutputMaxMeanMcseSD", output_diagnostics["maximum_output_mean_mcse_sd"], ".3f")
    add("OutputMinimumIntervalOverlap", output_diagnostics["minimum_pairwise_90_interval_overlap"], ".3f")

    sources = (gvax_path, gvax_endpoints_path, gvax_script_path, gvax_runner_path,
               evidence_path, posterior_path, exact_path, baseline_response_path,
               cy_sensitivity_path, selection_path, cy_summary_csv_path, release_path,
               summary_path, output_diagnostics_path, model_path, basis_path, prior_path)
    def source_label(path: Path) -> str:
        if recorded_source_root is not None and path.is_relative_to(recorded_source_root):
            return f"RECORDED_SOURCE/{path.relative_to(recorded_source_root)}"
        try:
            return str(path.relative_to(ROOT))
        except ValueError:
            return f"MODEL_ROOT/{path.name}"
    lines = [
        "% Generated by paper/figures/build_result_macros.py; do not edit by hand.",
        f"% Released fit: {fit_tag}",
        *[f"% sha256 {source_label(path)}: {sha256(path)}" for path in sources],
        "",
        *[rf"\newcommand{{\{name}}}{{{value}}}" for name, value in macros],
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if the macro file is stale")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--recorded-source-root", type=Path, help="archive containing the exact historical GVAX source files; recorded hashes are checked unchanged")
    args = parser.parse_args()
    model_root = Path(os.environ.get("MODEL_ROOT", ROOT.parent / "qspio-pdac")).resolve()
    rendered = make_macros(model_root, args.recorded_source_root)
    if args.check:
        if not args.output.exists() or args.output.read_text(encoding="utf-8") != rendered:
            raise SystemExit(f"STALE: regenerate {args.output.relative_to(ROOT)} with make paper-macros")
        print(f"OK: {args.output.relative_to(ROOT)} matches all generated records")
        return
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(f"Wrote {args.output.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
