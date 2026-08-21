#!/usr/bin/env python3
"""One-patient nominal dependency check for the C14 structural scope cut.

This is deliberately not a population-equivalence study. It runs the elicited
prior centre in five paper arms with and without the whole NK/XCL1/CXCL9/CXCR3
branch (ten local simulations total). Its only purpose is to expose hidden
downstream dependencies before structural deletion; the reduced-model refit,
not this diagnostic, determines calibration adequacy.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np

from run_c05_ablation import (
    ARMS,
    run_jobs,
    sha256,
    summarize,
)


DIRECT_NK_TARGETS = {"nk_fraction_baseline"}

ABLATIONS: dict[str, dict[str, float]] = {
    "whole_c14_branch": {
        "k_NK_rec": 0.0,
        "k_CXCR3_NK_rec": 0.0,
        "k_NK_kill": 0.0,
        "k_IFNg_NK_sec": 0.0,
        "k_XCL1_NK": 0.0,
        "Emax_XCL1": 0.0,
        "k_CXCR3_rec": 0.0,
        "k_CXCR3_Th_rec": 0.0,
    },
}


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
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
    prior = np.load(args.prior, allow_pickle=False)
    names = prior["names"].tolist()
    latent = prior["mu_0"].astype(float)
    logit = prior["logit"].astype(bool)
    centre = np.exp(latent)
    centre[logit] = 1.0 / (1.0 + np.exp(-latent[logit]))
    theta = centre[None, :]
    accepted = [0]
    model_root = args.model_root.resolve()
    binary = args.binary.resolve()
    common = {
        "names": names,
        "binary": binary,
        "model_root": model_root,
        "timeout_s": args.timeout,
        # The pre-reduction prior includes retired parameters; all retained
        # coordinates remain identical and are selected by name.
        "filter_parameters": True,
    }

    full = run_jobs(({
        "candidate": i, "condition": "full", "arm": arm,
        "theta": theta[i], **common,
    } for i in accepted for arm in ARMS), args.workers, "C14 full")
    full_failures = [r for r in full if not r.ok]
    if full_failures:
        raise SystemExit(f"full model had {len(full_failures)} failures")

    results = {}
    for label, overrides in ABLATIONS.items():
        runs = run_jobs(({
            "candidate": i, "condition": label, "arm": arm,
            "theta": theta[i], "overrides": overrides, **common,
        } for i in accepted for arm in ARMS), args.workers, f"C14 {label}")
        failures = [r for r in runs if not r.ok]
        if failures:
            results[label] = {
                "overrides": overrides,
                "solver_failures": [
                    {"candidate": r.candidate, "arm": r.arm,
                     "error": r.error} for r in failures
                ],
                "decision": "fails solver contract",
            }
            continue

        candidate = [replace(r, condition="ablated") for r in runs]
        inclusive = summarize(
            accepted=accepted, all_runs=[*full, *candidate],
            rows_path=args.rows, readouts_path=args.readouts,
            cohorts_path=args.cohorts, observables_path=args.observables,
        )
        entry = {
            "overrides": overrides,
            "all_targets": inclusive,
        }
        if label in {"tumour_nk_population", "whole_c14_branch"}:
            entry["excluding_direct_nk_target"] = summarize(
                accepted=accepted, all_runs=[*full, *candidate],
                rows_path=args.rows, readouts_path=args.readouts,
                cohorts_path=args.cohorts, observables_path=args.observables,
                contract_excluded_targets=DIRECT_NK_TARGETS,
            )
        results[label] = entry
        summary = inclusive["readout_effects"]
        print(
            f"{label}: pass={inclusive['decision_contract']['passes_all']} "
            f"median/p95 SD={summary['median_abs_observation_sd']:.6g}/"
            f"{summary['p95_abs_observation_sd']:.6g}",
            flush=True,
        )

    report = {
        "schema": "pdac-model-cut-nominal-check-v1",
        "cut_id": "C14",
        "mechanism": "NK/XCL1 and CXCL9/CXCR3 recruitment branch",
        "posterior_used": False,
        "direct_targets": sorted(DIRECT_NK_TARGETS),
        "design": {
            "kind": "elicited prior centre hidden-dependency diagnostic",
            "simulation_count": 2 * len(ARMS),
            "candidate_count": 1,
            "accepted_count": len(accepted),
            "accepted_candidate_indices": accepted,
            "prior_path": str(args.prior),
            "prior_sha256": sha256(args.prior),
            "arms": list(ARMS),
        },
        "model": {
            "root": str(model_root),
            "git_commit": subprocess.check_output(
                ["git", "-C", str(model_root), "rev-parse", "HEAD"],
                text=True,
            ).strip(),
            "binary": str(binary),
            "binary_sha256": sha256(binary),
            "param_xml_sha256": sha256(
                model_root / "resources/cpp/param_all.xml"),
        },
        "inputs": {
            "rows_sha256": sha256(args.rows),
            "readouts_sha256": sha256(args.readouts),
            "cohorts_sha256": sha256(args.cohorts),
            "observables_sha256": sha256(args.observables),
        },
        "ablations": results,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.output}", flush=True)


if __name__ == "__main__":
    main()
