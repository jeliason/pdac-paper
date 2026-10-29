#!/usr/bin/env python3
"""Select and simulate patients for the longitudinal biomarker figures.

The production treatment campaign retained compact day-0/day-21 reductions
locally and left the large raw trajectories on Rockfish.  This script selects a
deterministic display subset from the same released virtual-patient pool,
reruns the untreated and GVAX-plus-cyclophosphamide day-21 scenarios with the
pinned local QSP simulator. The downstream builders generate the main-text
trajectory figure and the cyclophosphamide-only sensitivity figure. The JSON
sidecar records the selection and simulator provenance.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
MODEL_ROOT = ROOT.parent / "qspio-pdac"
OUT = ROOT / "paper/analysis"
DATA = ROOT / "tmp/longitudinal_biomarker_data"

sys.path.insert(0, str(ROOT))
from campaign.generated import observables  # noqa: E402
from paper.figures.exact_treatment_analysis import (  # noqa: E402
    ARM_SCENARIOS,
    load_campaign,
)
from qsp_hpc.cpp.batch_runner import CppBatchRunner, FusedScenarioSpec  # noqa: E402


SCENARIO_FILES = {
    "untreated": ROOT / "reduce/scenarios/clinical_progression_day21.yaml",
    "gvax": MODEL_ROOT / "scenarios/gvax_neoadjuvant_zheng2022.yaml",
    "nivo": MODEL_ROOT / "scenarios/gvax_nivo_neoadjuvant_zheng2022.yaml",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def git_head(path: Path) -> str:
    return subprocess.run(
        ["git", "-C", str(path), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()


def select_display_patients(n: int, seed: int) -> tuple[pd.DataFrame, dict[str, object]]:
    frame, provenance = load_campaign(
        ROOT / "artifacts/exact_treatment_pool/patient_index.csv",
        ROOT / "artifacts/exact_treatment_reduced",
        ROOT / "artifacts/exact_treatment_pool/pool_meta.json",
    )
    valid = np.ones(len(frame), dtype=bool)
    for arm in ARM_SCENARIOS:
        ratio = frame[f"cd8_treg_ratio__{arm}"].to_numpy(dtype=float)
        valid &= (frame[f"status__{arm}"].to_numpy() == 0) & np.isfinite(ratio) & (ratio > 0)
    frame = frame.loc[valid].copy()
    frame["gvax_effect"] = np.log2(
        frame["cd8_treg_ratio__gvax"] / frame["cd8_treg_ratio__untreated"]
    )
    frame["nivo_effect"] = np.log2(
        frame["cd8_treg_ratio__nivo"] / frame["cd8_treg_ratio__gvax"]
    )

    medians = frame.groupby("population_id")[["gvax_effect", "nivo_effect"]].median()
    iqr = medians.quantile(0.75) - medians.quantile(0.25)
    score = ((medians - medians.median()) / iqr.replace(0, 1)).pow(2).sum(axis=1)
    population_id = int(score.idxmin())

    population = (
        frame.loc[frame.population_id == population_id]
        .sort_values("patient_id")
        .drop_duplicates("sample_index", keep="first")
    )
    if n > len(population):
        raise ValueError(f"requested {n} patients but typical population has {len(population)} unique usable rows")
    rng = np.random.default_rng(seed)
    chosen_rows = np.sort(rng.choice(len(population), size=n, replace=False))
    selected = population.iloc[chosen_rows].copy().sort_values("patient_id")
    record = {
        "population_id": population_id,
        "selection": (
            "Population minimizing squared standardized distance of its two median "
            "day-21 log2 treatment contrasts from the posterior medians; within that "
            "population, a fixed-seed simple random sample of unique common-complete patients."
        ),
        "random_seed": seed,
        "n_requested": n,
        "n_unique_usable_in_population": int(len(population)),
        "sample_indices": selected.sample_index.astype(int).tolist(),
        "patient_ids": selected.patient_id.astype(int).tolist(),
        "source_patient_index_sha256": provenance["patient_index_sha256"],
        "source_reduction_summary_sha256": provenance["reduction_summary_sha256"],
    }
    return selected, record


def run_subset(selected: pd.DataFrame, workers: int) -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    theta = pd.read_csv(ROOT / "artifacts/exact_treatment_pool/theta.csv")
    indexed = theta.set_index("sample_index")
    sample_indices = selected.sample_index.to_numpy(dtype=np.int64)
    selected_theta = indexed.loc[sample_indices]
    param_names = selected_theta.columns.tolist()
    matrix = selected_theta.to_numpy(dtype=float)

    binary = MODEL_ROOT / "cpp/sim/build/qsp_sim"
    template = MODEL_ROOT / "resources/cpp/param_all.xml"
    drug_metadata = MODEL_ROOT / "resources/cpp/drug_metadata.yaml"
    healthy_state = MODEL_ROOT / "resources/cpp/healthy_state.yaml"
    required = [
        binary,
        template,
        drug_metadata,
        healthy_state,
        SCENARIO_FILES["untreated"],
        SCENARIO_FILES["gvax"],
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError("missing simulator inputs: " + ", ".join(missing))

    runner = CppBatchRunner(
        binary_path=binary,
        template_path=template,
        healthy_state_yaml=healthy_state,
        default_timeout_s=180.0,
    )
    scenarios = [
        FusedScenarioSpec(
            name=arm,
            output_path=DATA / f"{arm}.parquet",
            scenario_yaml=SCENARIO_FILES[arm],
            drug_metadata_yaml=drug_metadata,
        )
        for arm in ("untreated", "gvax")
    ]
    results = runner.run_fused(
        theta_matrix=matrix,
        param_names=param_names,
        t_end_days=21.0,
        min_cadence_hours=12.0,
        scenarios=scenarios,
        sample_indices=sample_indices,
        workdir=ROOT / "tmp/spaghetti_qsp",
        max_workers=workers,
        per_sim_timeout_s=180.0,
    )
    failures = {
        arm: result.n_failed
        for arm, result in zip(("untreated", "gvax"), results)
    }
    if any(failures.values()):
        raise RuntimeError(f"one or more display-subset simulations failed: {failures}")


def safe_divide(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    return np.divide(
        numerator,
        denominator,
        out=np.full_like(np.asarray(numerator, dtype=float), np.nan),
        where=np.asarray(denominator, dtype=float) > 0,
    )


def row_endpoints(row: pd.Series) -> dict[str, np.ndarray]:
    states = {name: np.asarray(row[name], dtype=float) for name in observables.STATES}
    constants = {
        name: float(row[f"param:{name}"]) if f"param:{name}" in row else value
        for name, value in observables.CONSTANTS.items()
    }
    derived = observables.observables(states, constants=constants)
    cd8 = derived["CD8_total_T"]
    treg = derived["V_T.Treg"]
    exhausted = derived["CD8_exh_total_T"]
    nucleated = derived["nucleated_total_T"]
    return {
        "cd8_treg": safe_divide(cd8, treg),
        "cd8_fraction": safe_divide(cd8, nucleated),
        "treg_fraction": safe_divide(treg, nucleated),
        "exhausted_fraction": safe_divide(exhausted, nucleated),
    }


def load_trajectories() -> tuple[np.ndarray, dict[str, dict[str, np.ndarray]]]:
    grid = np.linspace(0.0, 21.0, 85)
    trajectories: dict[str, dict[str, list[np.ndarray]]] = {}
    expected_indices: np.ndarray | None = None
    for arm in ("untreated", "gvax"):
        frame = pd.read_parquet(DATA / f"{arm}.parquet").sort_values("sample_index")
        if not np.all(frame.status.to_numpy() == 0):
            raise ValueError(f"{arm} trajectory table contains failed rows")
        indices = frame.sample_index.to_numpy(dtype=np.int64)
        if expected_indices is None:
            expected_indices = indices
        elif not np.array_equal(indices, expected_indices):
            raise ValueError("trajectory arms do not contain the same paired patients")
        trajectories[arm] = {key: [] for key in ("cd8_treg", "cd8_fraction", "treg_fraction", "exhausted_fraction")}
        for _, row in frame.iterrows():
            time = np.asarray(row["time"], dtype=float)
            endpoints = row_endpoints(row)
            for key, values in endpoints.items():
                trajectories[arm][key].append(np.interp(grid, time, values))
        trajectories[arm] = {key: np.vstack(values) for key, values in trajectories[arm].items()}
    return grid, trajectories


def validate_day21_against_release(
    trajectories: dict[str, dict[str, np.ndarray]],
) -> dict[str, dict[str, float]]:
    """Audit reducer-equivalent and interpolated day-21 values.

    The production reducer selects the nearest saved solver row within 0.51
    day.  The nivolumab scenario continues to day 30, so day 21 is not itself
    guaranteed to be a saved boundary.  Validate the local rerun using that
    same nearest-row rule, while separately recording the discrepancy of a
    linear interpolation evaluated exactly at day 21.
    """
    audit: dict[str, dict[str, float]] = {}
    mapping = {
        "cd8_treg": "cd8_treg_ratio@21",
        "cd8_fraction": "cd8_fraction@21",
        "treg_fraction": "treg_fraction@21",
        "exhausted_fraction": "exhausted_cd8_fraction@21",
    }
    for arm in ("untreated", "gvax"):
        scenario = ARM_SCENARIOS[arm]
        released = (
            pd.read_parquet(ROOT / f"artifacts/exact_treatment_reduced/exact_{scenario}.parquet")
            .set_index("sample_index")
        )
        local = pd.read_parquet(DATA / f"{arm}.parquet").sort_values("sample_index")
        indices = local.sample_index.to_numpy(dtype=np.int64)
        local_endpoints = [row_endpoints(row) for _, row in local.iterrows()]
        nearest_indices = [
            int(np.argmin(np.abs(np.asarray(row["time"], dtype=float) - 21.0)))
            for _, row in local.iterrows()
        ]
        nearest_times = np.asarray(
            [np.asarray(row["time"], dtype=float)[index] for index, (_, row) in zip(nearest_indices, local.iterrows())]
        )
        for key, column in mapping.items():
            observed = released.loc[indices, column].to_numpy(dtype=float)
            nearest = np.asarray(
                [values[key][index] for values, index in zip(local_endpoints, nearest_indices)]
            )
            interpolated = trajectories[arm][key][:, -1]
            nearest_relative = np.abs(nearest - observed) / np.maximum(np.abs(observed), 1e-12)
            interpolated_relative = np.abs(interpolated - observed) / np.maximum(np.abs(observed), 1e-12)
            maximum_nearest = float(np.nanmax(nearest_relative))
            audit[f"{arm}:{key}"] = {
                "maximum_relative_error_reducer_equivalent": maximum_nearest,
                "median_relative_error_exact_day21_interpolation": float(np.nanmedian(interpolated_relative)),
                "maximum_relative_error_exact_day21_interpolation": float(np.nanmax(interpolated_relative)),
                "minimum_nearest_saved_day": float(np.min(nearest_times)),
                "maximum_nearest_saved_day": float(np.max(nearest_times)),
            }
            # Adaptive integration can differ at the final few significant
            # digits across architectures.  A 0.1% ceiling is tight relative
            # to any displayed interval while accommodating that variation.
            if maximum_nearest > 1e-3:
                raise ValueError(
                    f"local {arm} {key} rerun differs from released day-21 endpoint: "
                    f"maximum reducer-equivalent relative error {maximum_nearest:.3g}"
                )
    return audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--patients", type=int, default=60)
    parser.add_argument("--seed", type=int, default=20261026)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--reuse", action="store_true", help="reuse existing subset trajectory parquet files")
    args = parser.parse_args()

    selected, record = select_display_patients(args.patients, args.seed)
    if not args.reuse:
        run_subset(selected, args.workers)
    missing = [
        arm
        for arm in ("untreated", "gvax")
        if not (DATA / f"{arm}.parquet").exists()
    ]
    if missing:
        raise FileNotFoundError(f"missing trajectory tables for: {missing}; rerun without --reuse")

    grid, trajectories = load_trajectories()
    day21_check = validate_day21_against_release(trajectories)
    record.update(
        {
            "model_repository_commit": git_head(MODEL_ROOT),
            "qsp_sim_sha256": sha256(MODEL_ROOT / "cpp/sim/build/qsp_sim"),
            "theta_pool_sha256": sha256(ROOT / "artifacts/exact_treatment_pool/theta.csv"),
            "display_grid_days": grid.tolist(),
            "released_day21_audit": day21_check,
            "interpretation": (
                "Representative display subset. Posterior-wide biomarker inference remains "
                "defined by paper/analysis/baseline_response_summary.json."
            ),
        }
    )
    (OUT / "longitudinal_biomarker_selection.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
