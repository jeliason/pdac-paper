#!/usr/bin/env python3
"""Ten-simulation nominal check for removing the C08 APC-priming PD-1 edge.

One archived-prior-centre patient is run in five paper arms with the current
model and with ``alpha_PD1_costim = 0``. The costimulation amplitude is reduced
from 3 to 1.5105 divisions to preserve the documented nominal untreated factor
``1 - 0.5 * 0.993 = 0.5035``. This isolates loss of APC-side nivolumab
sensitivity from a spurious doubling of basal costimulation. It is a
hidden-dependency and arm-contrast diagnostic, not posterior evidence or an
equivalence test.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np

from run_c05_ablation import ARMS, run_jobs, sha256, summarize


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
    theta = np.exp(latent)
    theta[logit] = 1.0 / (1.0 + np.exp(-latent[logit]))
    model_root = args.model_root.resolve()
    binary = args.binary.resolve()
    common = {
        "candidate": 0,
        "theta": theta,
        "names": names,
        "binary": binary,
        "model_root": model_root,
        "timeout_s": args.timeout,
        "filter_parameters": True,
    }

    full = run_jobs(({
        **common, "condition": "full", "arm": arm,
    } for arm in ARMS), args.workers, "C08 full")
    cut = run_jobs(({
        **common, "condition": "cut", "arm": arm,
        "overrides": {
            "alpha_PD1_costim": 0.0,
            "N_div_costim": 1.5105,
        },
    } for arm in ARMS), args.workers, "C08 edge removed")
    failures = [r for r in [*full, *cut] if not r.ok]
    if failures:
        details = "; ".join(
            f"{r.condition}/{r.arm}: {r.error}" for r in failures)
        raise SystemExit(f"nominal check failed: {details}")

    comparison = summarize(
        accepted=[0],
        all_runs=[*full, *(replace(r, condition="ablated") for r in cut)],
        rows_path=args.rows,
        readouts_path=args.readouts,
        cohorts_path=args.cohorts,
        observables_path=args.observables,
        evaluation_excluded_targets={"nk_fraction_baseline"},
    )
    report = {
        "schema": "pdac-model-cut-nominal-check-v1",
        "cut_id": "C08",
        "mechanism": "nivolumab-sensitive APC/CD28 division-destiny edge",
        "posterior_used": False,
        "interpretation": (
            "Prior-centre hidden-dependency diagnostic only. Differences define "
            "updated-sampler refit criteria; passing would not establish "
            "population-level equivalence."
        ),
        "design": {
            "kind": "one patient at the archived prior centre across five arms",
            "accepted_count": 1,
            "simulation_count": 10,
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
        "intervention": {
            "alpha_PD1_costim": 0.0,
            "N_div_costim": 1.5105,
            "rationale": (
                "Fix basal costimulation at the documented nominal untreated "
                "value: 3 * (1 - 0.5 * 0.993) = 1.5105 divisions."
            ),
        },
        "structural_change": {
            "retired_parameter": "alpha_PD1_costim",
            "absorber": "N_div_costim",
            "absorber_old_value": 3.0,
            "absorber_new_value": 1.5105,
            "simbiology_species": 0,
            "simbiology_reactions": 0,
            "simbiology_parameters": -1,
            "natural_sampled_parameters": -1,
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
