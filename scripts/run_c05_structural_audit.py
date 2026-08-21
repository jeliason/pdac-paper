#!/usr/bin/env python3
"""Compare the structurally reduced C05 model with the immutable full model.

This uses the accepted 128-patient cohort frozen by ``c05-ablation.json`` and
the same five paper arms. The reference binary and model root come from commit
57ef59a; the candidate binary is generated after deleting the CCL5 species,
its four reactions, and the five natural parameters. Parameters absent from
the reduced XML are filtered while every retained patient value is identical.
No fitted virtual population or joint posterior is read.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from run_c05_ablation import (
    ARMS,
    natural_patient_draws,
    run_jobs,
    sha256,
    summarize,
)


def git_revision(root: Path) -> str | None:
    try:
        return subprocess.check_output(
            ["git", "-C", str(root), "rev-parse", "HEAD"], text=True,
        ).strip()
    except subprocess.CalledProcessError:
        return None


def git_diff_sha256(root: Path) -> str | None:
    try:
        diff = subprocess.check_output(
            ["git", "-C", str(root), "diff", "--binary"],
        )
    except subprocess.CalledProcessError:
        return None
    return hashlib.sha256(diff).hexdigest()


def parse_args() -> argparse.Namespace:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-binary", type=Path, required=True)
    parser.add_argument("--reference-model-root", type=Path, required=True)
    parser.add_argument("--reduced-binary", type=Path, required=True)
    parser.add_argument("--reduced-model-root", type=Path, required=True)
    parser.add_argument("--prior", type=Path, required=True)
    parser.add_argument("--rows", type=Path, required=True)
    parser.add_argument("--readouts", type=Path, required=True)
    parser.add_argument("--cohorts", type=Path,
                        default=root / "corpus/cohorts.yaml")
    parser.add_argument("--observables", type=Path,
                        default=root / "campaign/generated/observables.py")
    parser.add_argument("--functional-report", type=Path,
                        default=root / "paper/c05-ablation.json")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--timeout", type=float, default=300.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    functional = json.loads(args.functional_report.read_text())
    accepted = functional["design"]["accepted_candidate_indices"]
    candidate_count = functional["design"]["candidate_count"]
    theta, names = natural_patient_draws(args.prior, candidate_count)

    reference_common = {
        "names": names,
        "binary": args.reference_binary.resolve(),
        "model_root": args.reference_model_root.resolve(),
        "timeout_s": args.timeout,
    }
    reduced_common = {
        "names": names,
        "binary": args.reduced_binary.resolve(),
        "model_root": args.reduced_model_root.resolve(),
        "timeout_s": args.timeout,
        "filter_parameters": True,
    }
    reference = run_jobs(({
        "candidate": i, "condition": "full", "arm": arm,
        "theta": theta[i], **reference_common,
    } for i in accepted for arm in ARMS), args.workers, "C05 reference")
    reference_failures = [r for r in reference if not r.ok]
    if reference_failures:
        raise SystemExit(f"reference model had {len(reference_failures)} failures")

    reduced = run_jobs(({
        # summarize() calls the candidate condition "ablated"; here that
        # label denotes a genuinely reduced binary, not a parameter override.
        "candidate": i, "condition": "ablated", "arm": arm,
        "theta": theta[i], **reduced_common,
    } for i in accepted for arm in ARMS), args.workers, "C05 reduced")

    reduced_root = args.reduced_model_root.resolve()
    reference_root = args.reference_model_root.resolve()
    results = summarize(
        accepted=accepted, all_runs=[*reference, *reduced],
        rows_path=args.rows, readouts_path=args.readouts,
        cohorts_path=args.cohorts, observables_path=args.observables,
    )
    report = {
        "schema": "pdac-model-cut-structural-audit-v1",
        "cut_id": "C05",
        "mechanism": "CCL5/CCR5-specific Treg recruitment",
        "posterior_used": False,
        "comparison": "immutable full binary versus structurally reduced binary",
        "structural_delta": {
            "simbiology_species": -1,
            "simbiology_reactions": -4,
            "simbiology_parameters": -6,
            "removed_natural_parameters": [
                "k_CCL5_sec", "k_CCL5_deg", "CCL5_50_Treg",
                "k_CCR5_Treg_rec", "k_CCL5_sec_iCAF",
            ],
        },
        "design": {
            "kind": "frozen between-patient prior cohort",
            "seed": functional["design"]["seed"],
            "candidate_count": candidate_count,
            "accepted_count": len(accepted),
            "accepted_candidate_indices": accepted,
            "prior_path": str(args.prior),
            "prior_sha256": sha256(args.prior),
        },
        "reference_model": {
            "root": str(reference_root),
            "git_commit": git_revision(reference_root) or "57ef59a",
            "binary": str(args.reference_binary.resolve()),
            "binary_sha256": sha256(args.reference_binary),
            "param_xml_sha256": sha256(
                reference_root / "resources/cpp/param_all.xml"),
        },
        "reduced_model": {
            "root": str(reduced_root),
            "base_git_commit": git_revision(reduced_root),
            "working_diff_sha256": git_diff_sha256(reduced_root),
            "binary": str(args.reduced_binary.resolve()),
            "binary_sha256": sha256(args.reduced_binary),
            "param_xml_sha256": sha256(
                reduced_root / "resources/cpp/param_all.xml"),
        },
        "inputs": {
            "functional_report_sha256": sha256(args.functional_report),
            "rows_sha256": sha256(args.rows),
            "readouts_sha256": sha256(args.readouts),
            "cohorts_sha256": sha256(args.cohorts),
            "observables_sha256": sha256(args.observables),
        },
        "results": results,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.output}", flush=True)
    print(json.dumps(results["decision_contract"], indent=2), flush=True)


if __name__ == "__main__":
    main()
