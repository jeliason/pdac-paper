#!/usr/bin/env python3
"""Emit the fitted posterior patients for exact paired QSP simulations.

The exact treatment analysis represents 100 posterior populations with 500
eligibility-weighted patients each. Weighted systematic resampling can select
the same candidate more than once, so this writer simulates each distinct
parameter vector once and stores the complete patient-to-simulation mapping in
``patient_index.csv``. The systematic sample is deterministically shuffled
within each population so prefixes of 125, 250, and 500 patients provide nested
Monte Carlo convergence checks.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from paper.figures import build_posterior_results as results
from scripts.check_posterior_status import require_ready


FIT_TAG = results.FIT_TAG
RECOVERY_SEED = 20260906
PATIENT_SEED = 20260906
PATIENT_ORDER_SEED = 20260907


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "exact_treatment_pool",
    )
    parser.add_argument(
        "--bayes-vpop-paper-root", dest="bayes_vpop_paper_root",
        type=Path, default=results.default_bayes_vpop_paper()
    )
    parser.add_argument(
        "--model-root", type=Path, default=ROOT.parent / "qspio-pdac"
    )
    parser.add_argument("--draws-per-chain", type=int, default=25)
    parser.add_argument("--patients-per-population", type=int, default=500)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def git_state(path: Path) -> dict[str, object]:
    dirty_paths = subprocess.check_output(
        ["git", "-C", str(path), "status", "--porcelain"], text=True
    ).splitlines()
    return {
        "commit": subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
        ).strip(),
        "dirty": bool(dirty_paths),
        "dirty_paths": dirty_paths,
    }


def natural_parameters(latent: np.ndarray, logit: np.ndarray) -> np.ndarray:
    """Map log/logit patient coordinates to simulator parameter units."""
    natural = np.exp(latent)
    natural[:, logit] = 1.0 / (1.0 + np.exp(-latent[:, logit]))
    if not np.isfinite(natural).all() or (natural <= 0).any():
        raise ValueError("posterior pool contains non-finite or non-positive values")
    if logit.any() and (natural[:, logit] >= 1).any():
        raise ValueError("a bounded posterior parameter left (0, 1)")
    return natural


def main() -> None:
    require_ready()
    args = parse_args()
    if args.patients_per_population <= 0:
        raise ValueError("patients-per-population must be positive")

    bayes_vpop_paper_root = args.bayes_vpop_paper_root.resolve()
    model_root = args.model_root.resolve()
    artifact_hashes = results.require_inputs(bayes_vpop_paper_root)
    post = results.import_bayes_vpop_paper(bayes_vpop_paper_root)
    draws, locations = results.posterior_draws(post, args.draws_per_chain)
    if args.patients_per_population > post.N_PATIENTS:
        raise ValueError(
            f"requested {args.patients_per_population} patients from only "
            f"{post.N_PATIENTS} fixed candidate patients"
        )

    with np.load(ROOT / "artifacts" / "prior.npz") as prior:
        logit = prior["logit"].astype(bool)
    residuals = post.patient_residuals(seed=PATIENT_SEED)
    uniforms = (
        np.arange(args.patients_per_population) + 0.5
    ) / args.patients_per_population
    recovery_rng = np.random.default_rng(RECOVERY_SEED)
    order_rng = np.random.default_rng(PATIENT_ORDER_SEED)

    args.out.mkdir(parents=True, exist_ok=True)
    theta_path = args.out / "theta.csv"
    index_path = args.out / "patient_index.csv"
    fmt = ["%d"] + ["%.17g"] * post.P
    sample_offset = 0
    unique_counts = []

    with theta_path.open("w") as theta_stream, index_path.open(
        "w", newline=""
    ) as index_stream:
        theta_stream.write("sample_index," + ",".join(post.PARAM_NAMES) + "\n")
        index_writer = csv.writer(index_stream)
        index_writer.writerow(
            (
                "population_id",
                "patient_id",
                "sample_index",
                "candidate_index",
                "eligibility_probability",
            )
        )

        for population_id, draw in enumerate(draws):
            z_mu, z_w = post.recover(*draw, recovery_rng)
            mu, log_omega = post.parameters_from_z(z_mu, z_w)
            candidates = mu + np.exp(log_omega) * residuals
            weights = post.eligibility_probability(candidates)
            selected = np.minimum(
                np.searchsorted(np.cumsum(weights), uniforms * weights.sum()),
                len(candidates) - 1,
            )
            # Systematic resampling returns candidates in weight-CDF order.
            # Shuffle that order so prefixes are representative nested subsets.
            selected = selected[order_rng.permutation(len(selected))]
            unique, inverse = np.unique(selected, return_inverse=True)
            sample_indices = sample_offset + np.arange(len(unique))
            natural = natural_parameters(candidates[unique], logit)
            np.savetxt(
                theta_stream,
                np.column_stack((sample_indices, natural)),
                delimiter=",",
                fmt=fmt,
            )

            for patient_id, (local_index, candidate_index) in enumerate(
                zip(inverse, selected)
            ):
                index_writer.writerow(
                    (
                        population_id,
                        patient_id,
                        sample_offset + int(local_index),
                        int(candidate_index),
                        f"{weights[candidate_index]:.17g}",
                    )
                )
            sample_offset += len(unique)
            unique_counts.append(len(unique))
            if (population_id + 1) % 10 == 0:
                print(
                    f"posterior populations: {population_id + 1}/{len(draws)}; "
                    f"unique simulations {sample_offset:,}",
                    flush=True,
                )

    pool_meta = {
        "schema_version": 1,
        "purpose": "exact paired QSP treatment analysis",
        "fit_tag": FIT_TAG,
        "n_total": sample_offset,
        "n_design": sample_offset,
        "n_score": 0,
        "n_populations": len(draws),
        "n_candidate_patients_per_population": post.N_PATIENTS,
        "n_patients_per_population": args.patients_per_population,
        "n_patient_rows": len(draws) * args.patients_per_population,
        "nested_convergence_sizes": [125, 250, 500],
        "n_unique_per_population": unique_counts,
        "parameter_names": post.PARAM_NAMES,
        "posterior_draw_locations": locations,
        "seeds": {
            "omitted_coordinate_recovery": RECOVERY_SEED,
            "patient_residuals": PATIENT_SEED,
            "within_population_patient_order": PATIENT_ORDER_SEED,
        },
        "selection": (
            "eligibility-proportional systematic resampling, followed by a "
            "deterministic within-population shuffle for nested-prefix convergence; "
            "distinct selected parameter vectors simulated once and expanded by "
            "patient_index.csv"
        ),
        "source": {
            "pdac_paper": git_state(ROOT),
            "bayes_vpop_paper": git_state(bayes_vpop_paper_root),
            "posterior_reconstruction_code": {
                "path": "tools/pdac_numpy.py",
                "sha256": sha256(bayes_vpop_paper_root / "tools" / "pdac_numpy.py"),
            },
            "qspio_pdac": git_state(model_root),
            "posterior_artifacts": artifact_hashes,
        },
    }
    meta_path = args.out / "pool_meta.json"
    meta_path.write_text(json.dumps(pool_meta, indent=2) + "\n")

    manifest = {
        **pool_meta,
        "files": {
            "theta.csv": sha256(theta_path),
            "patient_index.csv": sha256(index_path),
            "pool_meta.json": sha256(meta_path),
        },
    }
    manifest_path = args.out / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        f"saved {len(draws)} x {args.patients_per_population:,} patient rows as "
        f"{sample_offset:,} unique exact simulations in {args.out}"
    )


if __name__ == "__main__":
    main()
