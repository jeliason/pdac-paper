#!/usr/bin/env python3
"""Ten-simulation nominal check for the C06 apCAF functional redesign.

One prior-centre patient is run in five paper arms with the pre-C06 executable
and the redesigned executable. This is a cheap structural diagnostic, not
posterior evidence and not an equivalence test; changed treatment readouts are
recorded as criteria for the required updated-sampler refit.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np

from run_c05_ablation import ARMS, run_jobs, sha256, summarize


def prior_centre(path: Path) -> tuple[np.ndarray, list[str]]:
    prior = np.load(path, allow_pickle=False)
    latent = prior["mu_0"].copy()
    logit = prior["logit"].astype(bool)
    theta = np.exp(latent)
    theta[logit] = 1.0 / (1.0 + np.exp(-latent[logit]))
    return theta, prior["names"].tolist()


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-binary", type=Path, required=True)
    parser.add_argument("--reference-param-xml", type=Path, required=True)
    parser.add_argument("--redesigned-binary", type=Path, required=True)
    parser.add_argument("--model-root", type=Path, required=True)
    parser.add_argument("--prior", type=Path, required=True)
    parser.add_argument("--rows", type=Path, required=True)
    parser.add_argument("--readouts", type=Path, required=True)
    parser.add_argument("--cohorts", type=Path,
                        default=root / "corpus/cohorts.yaml")
    parser.add_argument("--observables", type=Path,
                        default=root / "campaign/generated/observables.py")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--timeout", type=float, default=300.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.model_root = args.model_root.resolve()
    args.reference_binary = args.reference_binary.resolve()
    args.reference_param_xml = args.reference_param_xml.resolve()
    args.redesigned_binary = args.redesigned_binary.resolve()
    theta, names = prior_centre(args.prior)

    reference = run_jobs(({
        "candidate": 0, "condition": "full", "arm": arm,
        "theta": theta, "names": names,
        "binary": args.reference_binary, "model_root": args.model_root,
        "param_xml": args.reference_param_xml,
        "timeout_s": args.timeout, "filter_parameters": True,
    } for arm in ARMS), args.workers, "pre-C06")
    redesigned = run_jobs(({
        "candidate": 0, "condition": "ablated", "arm": arm,
        "theta": theta, "names": names,
        "binary": args.redesigned_binary, "model_root": args.model_root,
        "timeout_s": args.timeout, "filter_parameters": True,
        "overrides": {"k_apCAF_iTreg": 0.15},
    } for arm in ARMS), args.workers, "redesigned C06")
    failures = [r for r in [*reference, *redesigned] if not r.ok]
    if failures:
        details = "; ".join(
            f"{r.condition}/{r.arm}: {r.error}" for r in failures)
        raise SystemExit(f"nominal check failed: {details}")

    comparison = summarize(
        accepted=[0], all_runs=[*reference, *redesigned],
        rows_path=args.rows, readouts_path=args.readouts,
        cohorts_path=args.cohorts, observables_path=args.observables,
        evaluation_excluded_targets={"nk_fraction_baseline"},
    )
    report = {
        "schema": "pdac-model-cut-nominal-redesign-v1",
        "cut_id": "C06",
        "mechanism": "apCAF antigen-specific induced-Treg contribution",
        "posterior_used": False,
        "interpretation": (
            "Nominal structural diagnostic only. Differences define targets "
            "that the updated-sampler refit must recover; passing is not "
            "evidence of population-level equivalence."
        ),
        "design": {
            "kind": "one patient at the archived prior centre across five arms",
            "accepted_count": 1,
            "simulation_count": 10,
            "prior_path": str(args.prior),
            "prior_sha256": sha256(args.prior),
        },
        "reference_model": {
            "git_commit": "558dbdd",
            "binary": str(args.reference_binary),
            "binary_sha256": sha256(args.reference_binary),
            "param_xml": str(args.reference_param_xml),
            "param_xml_sha256": sha256(args.reference_param_xml),
        },
        "redesigned_model": {
            "git_commit": subprocess.check_output(
                ["git", "-C", str(args.model_root), "rev-parse", "HEAD"],
                text=True).strip(),
            "source_state": "working tree containing the C06 redesign",
            "binary": str(args.redesigned_binary),
            "binary_sha256": sha256(args.redesigned_binary),
            "param_xml": str(args.model_root / "resources/cpp/param_all.xml"),
            "param_xml_sha256": sha256(
                args.model_root / "resources/cpp/param_all.xml"),
        },
        "redesign": {
            "retired_parameters": [
                "k_apCAF_Treg", "k_P1_up_apCAF", "K_apCAF_Treg",
            ],
            "fixed_parameter_removed_from_patient_variation": "P1_50_apCAF",
            "shared_parameter": "k_apCAF_iTreg",
            "shared_value": 0.15,
            "structural_delta": {
                "simbiology_species": 0,
                "simbiology_reactions": -2,
                "simbiology_parameters": -2,
                "natural_sampled_parameters": -3,
            },
        },
        "inputs": {
            "rows_sha256": sha256(args.rows),
            "readouts_sha256": sha256(args.readouts),
            "cohorts_sha256": sha256(args.cohorts),
            "observables_sha256": sha256(args.observables),
        },
        "comparison": comparison,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.output}", flush=True)
    print(json.dumps(comparison["decision_contract"], indent=2), flush=True)


if __name__ == "__main__":
    main()
