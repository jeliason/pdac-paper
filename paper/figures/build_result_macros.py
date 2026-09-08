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


def make_macros(model_root: Path) -> str:
    evidence_path = PAPER / "evidence_numbers.json"
    posterior_path = PAPER / "numbers.json"
    exact_path = PAPER / "exact_treatment_numbers.json"
    emulator_accuracy_path = PAPER / "emulator_accuracy.json"
    release_path = PAPER / "posterior_status.json"
    evidence = load_json(evidence_path)
    posterior = load_json(posterior_path)
    exact = load_json(exact_path)
    emulator_accuracy = load_json(emulator_accuracy_path)
    release = load_json(release_path)

    require(release["status"] == "ready", "posterior release is not ready")
    require(posterior["valid_for_inference"] is True, "posterior results are not valid")
    fit_tag = release["fit_tag"]
    require(posterior["fit_tag"] == fit_tag, "posterior numbers use another fit")
    require(
        emulator_accuracy["used_by_fit_tag"] == fit_tag,
        "emulator accuracy record belongs to another fit",
    )
    emulator_provenance = emulator_accuracy["provenance"]
    emulator_path = ROOT / emulator_provenance["emulator_artifact"]
    require(emulator_path.exists(), f"missing emulator artifact: {emulator_path}")
    require(
        sha256(emulator_path) == emulator_provenance["emulator_sha256"],
        "emulator accuracy record belongs to another emulator artifact",
    )
    require(
        exact["posterior_release"]["fit_tag"] == fit_tag,
        "exact-treatment numbers use another fit",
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

    emulator_sets = emulator_accuracy["scoring_sets"]
    reference_scores = list(emulator_sets["reference_prior"]["scenarios"].values())
    hedge_scores = list(emulator_sets["hedge"]["scenarios"].values())
    add("EmulatorReferenceMedianRtwoMinimum",
        min(row["median_r2"] for row in reference_scores), ".3f")
    add("EmulatorReferenceMedianRtwoMaximum",
        max(row["median_r2"] for row in reference_scores), ".3f")
    add("EmulatorReferenceMinimumRtwo",
        min(row["minimum_r2"] for row in reference_scores), ".3f")
    add("EmulatorReferenceMaximumMeanBiasSD",
        max(row["maximum_absolute_mean_bias_sd"]
            for row in reference_scores), ".3f")
    add("EmulatorHedgeMedianRtwoMinimum",
        min(row["median_r2"] for row in hedge_scores), ".3f")
    add("EmulatorHedgeMedianRtwoMaximum",
        max(row["median_r2"] for row in hedge_scores), ".3f")
    add("EmulatorHedgeMinimumRtwo",
        min(row["minimum_r2"] for row in hedge_scores), ".3f")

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
    add("FitMaxRhat", diagnostics["maximum_ensemble_summary_rhat"], ".2f")
    add("FitMaxMeanRangeSD", diagnostics["maximum_run_mean_range_sd"], ".2f")
    add("FitMaxMeanMcseSD", diagnostics["maximum_mean_mcse_pooled_sd"], ".3f")
    add("FitWorstAutocorrelationTime", max(diagnostics["per_ensemble_maximum_tau"]), ",.0f")
    add("FitMinimumEffectiveIterations", diagnostics["minimum_total_effective_ensemble_iterations"], ".0f")
    add("OutputDiagnosticDrawsPerEnsemble", output_diagnostics["evaluated_draws_per_ensemble"])
    add("OutputMaxRhat", output_diagnostics["maximum_output_rhat"], ".3f")
    add("OutputMaxMeanRangeSD", output_diagnostics["maximum_output_mean_range_sd"], ".2f")
    add("OutputMaxMeanMcseSD", output_diagnostics["maximum_output_mean_mcse_sd"], ".3f")
    add("OutputMinimumIntervalOverlap", output_diagnostics["minimum_pairwise_90_interval_overlap"], ".3f")

    sources = (evidence_path, posterior_path, exact_path, release_path,
               summary_path, output_diagnostics_path, model_path, basis_path, prior_path)
    def source_label(path: Path) -> str:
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
    args = parser.parse_args()
    model_root = Path(os.environ.get("MODEL_ROOT", ROOT.parent / "qspio-pdac")).resolve()
    rendered = make_macros(model_root)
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
