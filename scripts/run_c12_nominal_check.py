#!/usr/bin/env python3
"""One-patient nominal dependency check for the C12 parameter merge.

This is deliberately not a population-equivalence study. It runs the elicited
prior centre in five paper arms with the original CD4/CD8 amplitudes and with
both amplitudes set to their shared log-scale midpoint (ten local simulations
total). Its only purpose is to expose unexpected nominal consequences before
the structural merge; the reduced-model refit determines calibration adequacy.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np

from run_c05_ablation import ARMS, run_jobs, sha256, summarize


SHARED_VALUE = math.sqrt(4.0 * 6.0)
MERGE_OVERRIDES = {
    "f_epitope_spread_CD8": SHARED_VALUE,
    "f_epitope_spread_CD4": SHARED_VALUE,
}
RETIRED_TARGETS = {"nk_fraction_baseline"}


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
        "filter_parameters": True,
    }

    full = run_jobs(({
        "candidate": 0, "condition": "full", "arm": arm,
        "theta": theta[0], **common,
    } for arm in ARMS), args.workers, "C12 separate amplitudes")
    failures = [run for run in full if not run.ok]
    if failures:
        raise SystemExit(f"full model had {len(failures)} failures")

    merged = run_jobs(({
        "candidate": 0, "condition": "shared", "arm": arm,
        "theta": theta[0], "overrides": MERGE_OVERRIDES, **common,
    } for arm in ARMS), args.workers, "C12 shared amplitude")
    failures = [run for run in merged if not run.ok]
    if failures:
        raise SystemExit(f"shared-amplitude model had {len(failures)} failures")

    comparison = summarize(
        accepted=accepted,
        all_runs=[*full, *(replace(run, condition="ablated") for run in merged)],
        rows_path=args.rows,
        readouts_path=args.readouts,
        cohorts_path=args.cohorts,
        observables_path=args.observables,
        evaluation_excluded_targets=RETIRED_TARGETS,
    )
    report = {
        "schema": "pdac-model-cut-nominal-merge-v1",
        "cut_id": "C12",
        "mechanism": "separate CD4 and CD8 GVAX epitope-spreading amplitudes",
        "posterior_used": False,
        "design": {
            "kind": "elicited prior-centre hidden-dependency diagnostic",
            "simulation_count": 2 * len(ARMS),
            "candidate_count": 1,
            "accepted_count": 1,
            "prior_path": str(args.prior),
            "prior_sha256": sha256(args.prior),
            "arms": list(ARMS),
        },
        "merge": {
            "retired_parameters": sorted(MERGE_OVERRIDES),
            "shared_parameter": "f_epitope_spread",
            "shared_value": SHARED_VALUE,
            "center_rule": "geometric mean of the two elicited medians",
            "diagnostic_overrides": MERGE_OVERRIDES,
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
        "comparison": comparison,
        "interpretation": (
            "Scope diagnostic only; updated-sampler reduced-model refit is the "
            "acceptance test."
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    effects = comparison["readout_effects"]
    print(
        "C12 shared amplitude: "
        f"pass={comparison['decision_contract']['passes_all']} "
        f"median/p95 SD={effects['median_abs_observation_sd']:.6g}/"
        f"{effects['p95_abs_observation_sd']:.6g}",
        flush=True,
    )
    print(f"wrote {args.output}", flush=True)


if __name__ == "__main__":
    main()
