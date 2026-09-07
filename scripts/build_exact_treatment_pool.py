#!/usr/bin/env python3
"""Emit the fitted posterior patients for exact paired QSP simulations.

The manuscript analysis represents 100 posterior populations with 2,000
eligibility-weighted patients each. Weighted systematic resampling can select
the same candidate more than once, so this writer simulates each distinct
parameter vector once and stores the complete patient-to-simulation mapping in
``patient_index.csv``. Expanding through that mapping exactly reconstructs the
manuscript populations without paying repeatedly for identical QSP solves.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from paper.figures import build_posterior_results as results


ROOT = Path(__file__).resolve().parents[1]
FIT_TAG = results.FIT_TAG
RECOVERY_SEED = 20260906
PATIENT_SEED = 20260906


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "exact_treatment_pool",
    )
    parser.add_argument(
        "--vpop2-root", type=Path, default=ROOT.parent / "vpop2"
    )
    parser.add_argument(
        "--model-root", type=Path, default=ROOT.parent / "qspio-pdac"
    )
    parser.add_argument("--draws-per-chain", type=int, default=25)
    parser.add_argument("--patients-per-population", type=int, default=2000)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def git_state(path: Path) -> dict[str, object]:
    return {
        "commit": subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
        ).strip(),
        "dirty": bool(
            subprocess.check_output(
                ["git", "-C", str(path), "status", "--porcelain"], text=True
            ).strip()
        ),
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
    args = parse_args()
    if args.patients_per_population <= 0:
        raise ValueError("patients-per-population must be positive")

    vpop2_root = args.vpop2_root.resolve()
    model_root = args.model_root.resolve()
    artifact_hashes = results.require_inputs(vpop2_root)
    post = results.import_vpop2(vpop2_root)
    draws, locations = results.posterior_draws(post, args.draws_per_chain)
    if args.patients_per_population != post.N_PATIENTS:
        raise ValueError(
            f"this fit uses {post.N_PATIENTS} candidate patients per population; "
            "changing the requested count would change the analysis population"
        )

    with np.load(ROOT / "artifacts" / "prior.npz") as prior:
        logit = prior["logit"].astype(bool)
    residuals = post.patient_residuals(seed=PATIENT_SEED)
    uniforms = (np.arange(post.N_PATIENTS) + 0.5) / post.N_PATIENTS
    recovery_rng = np.random.default_rng(RECOVERY_SEED)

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
        "n_patients_per_population": post.N_PATIENTS,
        "n_patient_rows": len(draws) * post.N_PATIENTS,
        "n_unique_per_population": unique_counts,
        "parameter_names": post.PARAM_NAMES,
        "posterior_draw_locations": locations,
        "seeds": {
            "omitted_coordinate_recovery": RECOVERY_SEED,
            "patient_residuals": PATIENT_SEED,
        },
        "selection": (
            "eligibility-proportional systematic resampling; distinct selected "
            "parameter vectors simulated once and expanded by patient_index.csv"
        ),
        "source": {
            "pdac_paper": git_state(ROOT),
            "vpop2": git_state(vpop2_root),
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
        f"saved {len(draws)} x {post.N_PATIENTS:,} patient rows as "
        f"{sample_offset:,} unique exact simulations in {args.out}"
    )


if __name__ == "__main__":
    main()
