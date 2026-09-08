"""Load and summarize paired exact-QSP treatment trajectories."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ARM_SCENARIOS = {
    "untreated": "clinical_progression",
    "gvax": "gvax_neoadjuvant_zheng2022",
    "nivo": "gvax_nivo_neoadjuvant_zheng2022",
}
DIAGNOSIS_SCENARIO = "baseline_no_treatment"
ARM_LABELS = {
    "untreated": "Untreated",
    "gvax": "GVAX + Cy",
    "nivo": "+ nivolumab",
}
ENDPOINTS = (
    "tumor_volume_ml",
    "cd8_fraction",
    "treg_fraction",
    "exhausted_cd8_fraction",
    "cd8_treg_ratio",
    "progenitor_exhausted_fraction_of_cd8",
    "terminally_exhausted_fraction_of_cd8",
    "m1_m2_ratio",
    "cdc_density_cells_per_ml",
    "mature_cdc_fraction",
    "collagen_volume_fraction",
    "icaf_fraction_of_caf",
)
POPULATION_QUANTILES = np.asarray((0.10, 0.50, 0.90))
POSTERIOR_INTERVAL = np.asarray((0.05, 0.50, 0.95))
CONVERGENCE_SIZES = (125, 250, 500)
CONTRASTS = {
    "gvax_vs_untreated": ("gvax", "untreated"),
    "nivo_vs_gvax": ("nivo", "gvax"),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_campaign(
    index_path: Path,
    reduced_dir: Path,
    pool_meta_path: Path,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Restore patient rows and validate the reduced campaign provenance."""
    pool_meta = json.loads(pool_meta_path.read_text())
    summary_path = reduced_dir / "summary.json"
    summary = json.loads(summary_path.read_text())
    expected = int(pool_meta["n_total"])
    if int(summary["expected_rows_per_arm"]) != expected:
        raise ValueError("reduced campaign row count does not match pool metadata")
    if summary["pool_meta_sha256"] != sha256(pool_meta_path):
        raise ValueError("reduced campaign was produced from different pool metadata")
    if summary.get("pool_fit_tag") != pool_meta.get("fit_tag"):
        raise ValueError("reduced campaign fit tag does not match the patient pool")

    index = pd.read_csv(index_path)
    required_index = {"population_id", "patient_id", "sample_index"}
    if not required_index.issubset(index.columns):
        raise ValueError("patient index is missing identity columns")
    if index.duplicated(["population_id", "patient_id"]).any():
        raise ValueError("patient index contains duplicate population/patient rows")
    expected_patient_rows = int(pool_meta["n_patient_rows"])
    if len(index) != expected_patient_rows:
        raise ValueError(
            f"patient index has {len(index):,} rows, expected {expected_patient_rows:,}"
        )

    counts = index.groupby("population_id")["patient_id"].count()
    population_size = int(pool_meta["n_patients_per_population"])
    if len(counts) != int(pool_meta["n_populations"]) or not np.all(
        counts.to_numpy() == population_size
    ):
        raise ValueError("patient index does not contain a complete rectangular population")
    for _, group in index.groupby("population_id"):
        if not np.array_equal(np.sort(group["patient_id"]), np.arange(population_size)):
            raise ValueError("patient ids must span 0 through population size minus one")

    restored = index.copy()
    for arm, scenario in ARM_SCENARIOS.items():
        path = reduced_dir / f"exact_{scenario}.parquet"
        arm_record = summary["arms"][scenario]
        if arm_record["sha256"] != sha256(path):
            raise ValueError(f"{scenario} reduced-file hash does not match summary")
        table = pd.read_parquet(path)
        if len(table) != expected or table["sample_index"].duplicated().any():
            raise ValueError(f"{scenario} does not contain one row per exact simulation")
        columns = ["sample_index", "status"] + [f"{name}@21" for name in ENDPOINTS]
        missing = [column for column in columns if column not in table]
        if missing:
            raise ValueError(f"{scenario} is missing exact endpoints: {missing}")
        table = table[columns].rename(
            columns={
                "status": f"status__{arm}",
                **{f"{name}@21": f"{name}__{arm}" for name in ENDPOINTS},
            }
        )
        restored = restored.merge(
            table, on="sample_index", how="left", validate="many_to_one"
        )

    diagnosis_path = reduced_dir / f"exact_{DIAGNOSIS_SCENARIO}.parquet"
    diagnosis_record = summary["arms"][DIAGNOSIS_SCENARIO]
    if diagnosis_record["sha256"] != sha256(diagnosis_path):
        raise ValueError("diagnosis-state reduced-file hash does not match summary")
    diagnosis = pd.read_parquet(diagnosis_path)
    if len(diagnosis) != expected or diagnosis["sample_index"].duplicated().any():
        raise ValueError("diagnosis state does not contain one row per exact simulation")
    diagnosis_columns = ["sample_index", "status", "cd8_treg_ratio@0"]
    missing = [column for column in diagnosis_columns if column not in diagnosis]
    if missing:
        raise ValueError(f"diagnosis state is missing exact endpoints: {missing}")
    diagnosis = diagnosis[diagnosis_columns].rename(
        columns={
            "status": "status__diagnosis",
            "cd8_treg_ratio@0": "cd8_treg_ratio__diagnosis",
        }
    )
    restored = restored.merge(
        diagnosis, on="sample_index", how="left", validate="many_to_one"
    )

    status_columns = [f"status__{arm}" for arm in ARM_SCENARIOS] + [
        "status__diagnosis"
    ]
    if restored[status_columns].isna().any().any():
        raise ValueError("one or more mapped patients are absent from a treatment arm")
    provenance = {
        "pool_meta": pool_meta,
        "reduction_summary": summary,
        "patient_index_sha256": sha256(index_path),
        "reduction_summary_sha256": sha256(summary_path),
    }
    return restored, provenance


def summarize_population_prefix(frame: pd.DataFrame, size: int) -> dict[str, object]:
    """Summarize one nested patient prefix within every posterior population."""
    if size <= 0:
        raise ValueError("population prefix must be positive")
    selected = frame.loc[frame["patient_id"] < size].copy()
    population_ids = np.sort(frame["population_id"].unique())
    raw_counts = selected.groupby("population_id").size().reindex(population_ids, fill_value=0)
    if not np.all(raw_counts.to_numpy() == size):
        raise ValueError(f"population prefix {size} is incomplete")

    summaries: dict[str, object] = {
        "population_size": size,
        "population_ids": population_ids,
        "endpoints": {},
        "endpoint_complete_counts": {},
        "contrasts": {},
        "contrast_quantiles": {},
        "response_categories": {},
        "diagnosis_change_categories": {},
    }
    status_ok = np.logical_and.reduce(
        [selected[f"status__{arm}"].to_numpy() == 0 for arm in ARM_SCENARIOS]
    )

    for endpoint in ENDPOINTS:
        values = {
            arm: selected[f"{endpoint}__{arm}"].to_numpy(dtype=float)
            for arm in ARM_SCENARIOS
        }
        valid = status_ok & np.logical_and.reduce(
            [np.isfinite(arm_values) for arm_values in values.values()]
        )
        endpoint_quantiles = {arm: [] for arm in ARM_SCENARIOS}
        complete_counts = []
        for population_id in population_ids:
            in_population = selected["population_id"].to_numpy() == population_id
            usable = in_population & valid
            complete_counts.append(int(usable.sum()))
            if not usable.any():
                raise ValueError(
                    f"no complete {endpoint} patients in population {population_id}"
                )
            for arm in ARM_SCENARIOS:
                endpoint_quantiles[arm].append(
                    np.quantile(values[arm][usable], POPULATION_QUANTILES)
                )
        summaries["endpoints"][endpoint] = {
            arm: np.asarray(rows) for arm, rows in endpoint_quantiles.items()
        }
        summaries["endpoint_complete_counts"][endpoint] = np.asarray(complete_counts)

    balance = {
        arm: selected[f"cd8_treg_ratio__{arm}"].to_numpy(dtype=float)
        for arm in ARM_SCENARIOS
    }
    balance_valid = status_ok & np.logical_and.reduce(
        [np.isfinite(values) & (values > 0) for values in balance.values()]
    )
    diagnosis_balance = selected["cd8_treg_ratio__diagnosis"].to_numpy(dtype=float)
    diagnosis_valid = (
        balance_valid
        & (selected["status__diagnosis"].to_numpy() == 0)
        & np.isfinite(diagnosis_balance)
        & (diagnosis_balance > 0)
    )
    for arm in ARM_SCENARIOS:
        categories = []
        for population_id in population_ids:
            usable = (
                (selected["population_id"].to_numpy() == population_id)
                & diagnosis_valid
            )
            fold_change = balance[arm][usable] / diagnosis_balance[usable]
            if not len(fold_change):
                raise ValueError(
                    f"no complete diagnosis-to-day-21 patients in population {population_id}"
                )
            categories.append(
                (
                    np.mean(fold_change < 0.8),
                    np.mean((fold_change >= 0.8) & (fold_change <= 1.2)),
                    np.mean(fold_change > 1.2),
                )
            )
        summaries["diagnosis_change_categories"][arm] = np.asarray(categories)
    for contrast, (numerator, denominator) in CONTRASTS.items():
        patient_deltas = []
        quantiles = []
        categories = {f"{threshold}pct": [] for threshold in (10, 20, 50)}
        for population_id in population_ids:
            usable = (
                (selected["population_id"].to_numpy() == population_id)
                & balance_valid
            )
            delta = np.log2(balance[numerator][usable] / balance[denominator][usable])
            if not len(delta):
                raise ValueError(
                    f"no complete CD8/Treg contrast patients in population {population_id}"
                )
            patient_deltas.append(delta)
            quantiles.append(np.quantile(delta, POPULATION_QUANTILES))
            for threshold in (10, 20, 50):
                fraction = threshold / 100
                lower, upper = np.log2(1 - fraction), np.log2(1 + fraction)
                categories[f"{threshold}pct"].append(
                    (
                        np.mean(delta < lower),
                        np.mean((delta >= lower) & (delta <= upper)),
                        np.mean(delta > upper),
                    )
                )
        summaries["contrasts"][contrast] = patient_deltas
        summaries["contrast_quantiles"][contrast] = np.asarray(quantiles)
        summaries["response_categories"][contrast] = {
            threshold: np.asarray(rows) for threshold, rows in categories.items()
        }
    return summaries


def posterior_interval(values: np.ndarray) -> np.ndarray:
    """Return q05, median, and q95 across posterior population states."""
    return np.quantile(values, POSTERIOR_INTERVAL, axis=0)


def convergence_record(summaries: dict[int, dict[str, object]]) -> dict[str, object]:
    """Create JSON-ready comparisons across nested population sizes."""
    record: dict[str, object] = {}
    for size in sorted(summaries):
        summary = summaries[size]
        record[str(size)] = {
            "minimum_complete_patients": {
                endpoint: int(np.min(counts))
                for endpoint, counts in summary["endpoint_complete_counts"].items()
            },
            "posterior_median_of_patient_median": {
                endpoint: {
                    arm: float(np.median(values[:, 1]))
                    for arm, values in arms.items()
                }
                for endpoint, arms in summary["endpoints"].items()
            },
            "contrast_patient_median": {
                contrast: float(np.median(values[:, 1]))
                for contrast, values in summary["contrast_quantiles"].items()
            },
            "response_fraction_20pct": {
                contrast: {
                    label: float(np.median(values[:, index]))
                    for index, label in enumerate(("unfavorable", "neutral", "favorable"))
                }
                for contrast, values in (
                    (name, categories["20pct"])
                    for name, categories in summary["response_categories"].items()
                )
            },
        }
    return record
