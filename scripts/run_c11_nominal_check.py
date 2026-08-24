#!/usr/bin/env python3
"""Ten-simulation nominal check for collapsing three IL-6 sources into one.

The archived-prior-centre patient is first run in five paper arms. Source flux
fractions are traced from the live iCAF, cancer, and TAM populations. The
diagnosis total is then absorbed into one iCAF-scaled effective source while
the cancer and TAM source rates are set to zero, and the five arms are rerun.
This is a structural diagnostic, not posterior evidence or an equivalence test.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np

from run_c05_ablation import ARMS, interpolate, run_jobs, sha256, summarize


SOURCE_NAMES = ("k_IL6_sec_iCAF", "k_IL6_sec_C", "k_IL6_sec_TAM")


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


def source_flux(result, at: float, rates: dict[str, float]) -> dict:
    populations = {
        "iCAF": interpolate(result, "V_T.iCAF", at),
        "cancer": interpolate(result, "V_T.C1", at),
        "TAM": (interpolate(result, "V_T.Mac_M1", at)
                + interpolate(result, "V_T.Mac_M2", at)),
    }
    fluxes = {
        "iCAF": rates["k_IL6_sec_iCAF"] * populations["iCAF"],
        "cancer": rates["k_IL6_sec_C"] * populations["cancer"],
        "TAM": rates["k_IL6_sec_TAM"] * populations["TAM"],
    }
    total = sum(fluxes.values())
    return {
        "day": at,
        "populations": populations,
        "fluxes": fluxes,
        "fractions": {name: value / total for name, value in fluxes.items()},
        "iCAF_absorbing_rate": total / populations["iCAF"],
    }


def main() -> None:
    args = parse_args()
    prior = np.load(args.prior, allow_pickle=False)
    names = prior["names"].tolist()
    latent = prior["mu_0"].astype(float)
    logit = prior["logit"].astype(bool)
    theta = np.exp(latent)
    theta[logit] = 1.0 / (1.0 + np.exp(-latent[logit]))
    centre = dict(zip(names, theta.tolist()))
    rates = {name: centre[name] for name in SOURCE_NAMES}
    model_root = args.model_root.resolve()
    binary = args.binary.resolve()
    current_structure_overrides = {
        "N_div_costim": 1.5105,
        "k_apCAF_iTreg": 0.15,
    }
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
        "overrides": current_structure_overrides,
    } for arm in ARMS), args.workers, "C11 full")
    failures = [r for r in full if not r.ok]
    if failures:
        raise SystemExit(f"full model had {len(failures)} failures")

    full_by_arm = {r.arm: r for r in full}
    diagnosis = source_flux(
        full_by_arm["baseline_no_treatment"], 0.0, rates)
    effective_rate = diagnosis["iCAF_absorbing_rate"]
    cut_overrides = {
        **current_structure_overrides,
        "k_IL6_sec_iCAF": effective_rate,
        "k_IL6_sec_C": 0.0,
        "k_IL6_sec_TAM": 0.0,
    }
    cut = run_jobs(({
        **common, "condition": "cut", "arm": arm,
        "overrides": cut_overrides,
    } for arm in ARMS), args.workers, "C11 one effective source")
    failures = [r for r in cut if not r.ok]
    if failures:
        raise SystemExit(f"cut model had {len(failures)} failures")

    comparison = summarize(
        accepted=[0],
        all_runs=[*full, *(replace(r, condition="ablated") for r in cut)],
        rows_path=args.rows,
        readouts_path=args.readouts,
        cohorts_path=args.cohorts,
        observables_path=args.observables,
        evaluation_excluded_targets={"nk_fraction_baseline"},
    )
    trace = {}
    for arm, result in sorted(full_by_arm.items()):
        endpoint = float(ARMS[arm])
        trace[arm] = {
            "diagnosis": source_flux(result, 0.0, rates),
            "endpoint": source_flux(result, endpoint, rates),
        }

    report = {
        "schema": "pdac-model-cut-nominal-source-collapse-v1",
        "cut_id": "C11",
        "mechanism": "iCAF, cancer, and TAM IL-6 source attribution",
        "posterior_used": False,
        "interpretation": (
            "Prior-centre source-flux and hidden-dependency diagnostic only. "
            "The updated-sampler refit determines calibration adequacy."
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
        "source_rates": rates,
        "source_trace": trace,
        "collapse": {
            "retired_parameters": ["k_IL6_sec_C", "k_IL6_sec_TAM"],
            "retained_coordinate_before_rename": "k_IL6_sec_iCAF",
            "effective_rate": effective_rate,
            "absorber_basis": "preserve total IL-6 source flux at diagnosis",
            "structural_delta": {
                "simbiology_species": 0,
                "simbiology_reactions": -2,
                "simbiology_parameters": -2,
                "natural_sampled_parameters": -2,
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
    print(f"effective rate: {effective_rate:.12g}", flush=True)
    print(f"wrote {args.output}", flush=True)
    print(json.dumps(comparison["decision_contract"], indent=2), flush=True)


if __name__ == "__main__":
    main()
