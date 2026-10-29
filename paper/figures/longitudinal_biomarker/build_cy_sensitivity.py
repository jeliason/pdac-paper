#!/usr/bin/env python3
"""Run and summarize a Cy-only counterfactual in the plotted population."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[3]
MODEL_ROOT = ROOT.parent / "qspio-pdac"
OUT = ROOT / "paper/analysis"
DATA = ROOT / "tmp/longitudinal_biomarker_data"
SCENARIO = Path(__file__).resolve().parent / "cyclophosphamide_only_day21.yaml"
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp/cache"))
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from paper.figures.longitudinal_biomarker.build_trajectories import (  # noqa: E402
    load_trajectories,
    row_endpoints,
    sha256,
)
from qsp_hpc.cpp.batch_runner import CppBatchRunner, FusedScenarioSpec  # noqa: E402


BLUE = "#4C78A8"
ORANGE = "#D55E00"
NAVY = "#263449"
GRID = "#E2E8F0"


def run_cy_only() -> Path:
    output = DATA / "cy_only.parquet"
    sample_indices = (
        pd.read_parquet(DATA / "gvax.parquet", columns=["sample_index"])
        .sort_values("sample_index")
        .sample_index.to_numpy(np.int64)
    )
    theta = pd.read_csv(ROOT / "artifacts/exact_treatment_pool/theta.csv").set_index(
        "sample_index"
    )
    selected = theta.loc[sample_indices]
    runner = CppBatchRunner(
        binary_path=MODEL_ROOT / "cpp/sim/build/qsp_sim",
        template_path=MODEL_ROOT / "resources/cpp/param_all.xml",
        healthy_state_yaml=MODEL_ROOT / "resources/cpp/healthy_state.yaml",
        default_timeout_s=180.0,
    )
    results = runner.run_fused(
        theta_matrix=selected.to_numpy(float),
        param_names=selected.columns.tolist(),
        t_end_days=21.0,
        min_cadence_hours=12.0,
        scenarios=[
            FusedScenarioSpec(
                name="cy_only",
                output_path=output,
                scenario_yaml=SCENARIO,
                drug_metadata_yaml=MODEL_ROOT / "resources/cpp/drug_metadata.yaml",
            )
        ],
        sample_indices=sample_indices,
        workdir=ROOT / "tmp/cy_only_qsp",
        max_workers=min(8, os.cpu_count() or 1),
        per_sim_timeout_s=180.0,
    )
    if results[0].n_failed:
        raise RuntimeError(f"Cy-only simulation failures: {results[0].n_failed}")
    return output


def load_cy_trajectories(grid: np.ndarray) -> dict[str, np.ndarray]:
    frame = pd.read_parquet(DATA / "cy_only.parquet").sort_values("sample_index")
    if not np.all(frame.status.to_numpy() == 0):
        raise ValueError("Cy-only trajectory table contains failed rows")
    values = {
        key: []
        for key in ("cd8_treg", "cd8_fraction", "treg_fraction", "exhausted_fraction")
    }
    for _, row in frame.iterrows():
        endpoints = row_endpoints(row)
        time = np.asarray(row.time, dtype=float)
        for key, endpoint in endpoints.items():
            values[key].append(np.interp(grid, time, endpoint))
    return {key: np.vstack(curves) for key, curves in values.items()}


def baseline_pex() -> np.ndarray:
    samples = (
        pd.read_parquet(DATA / "gvax.parquet", columns=["sample_index"])
        .sort_values("sample_index")
    )
    baseline = pd.read_parquet(
        ROOT / "artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet",
        columns=["sample_index", "progenitor_exhausted_fraction_of_cd8@0"],
    )
    return samples.merge(baseline, on="sample_index", validate="one_to_one")[
        "progenitor_exhausted_fraction_of_cd8@0"
    ].to_numpy(float)


def summarize(
    grid: np.ndarray,
    standard: dict[str, dict[str, np.ndarray]],
    cy: dict[str, np.ndarray],
    pex: np.ndarray,
) -> pd.DataFrame:
    contrasts = {
        "cy_vs_untreated": {
            endpoint: np.log2(cy[endpoint] / standard["untreated"][endpoint])
            for endpoint in cy
        },
        "gvax_increment_vs_cy": {
            endpoint: np.log2(standard["gvax"][endpoint] / cy[endpoint])
            for endpoint in cy
        },
        "gvax_cy_vs_untreated": {
            endpoint: np.log2(
                standard["gvax"][endpoint] / standard["untreated"][endpoint]
            )
            for endpoint in cy
        },
    }
    lower, upper = np.quantile(pex, [1 / 3, 2 / 3])
    groups = {"all": np.ones(len(pex), dtype=bool), "lower_pex_third": pex <= lower, "upper_pex_third": pex >= upper}
    records: list[dict[str, object]] = []
    for contrast, endpoints in contrasts.items():
        for endpoint, curves in endpoints.items():
            for day in (7, 10, 14, 21):
                index = int(np.argmin(np.abs(grid - day)))
                for group, mask in groups.items():
                    records.append(
                        {
                            "contrast": contrast,
                            "endpoint": endpoint,
                            "day": float(grid[index]),
                            "group": group,
                            "n": int(mask.sum()),
                            "median_log2_fold_change": float(np.median(curves[mask, index])),
                        }
                    )
            rho, pvalue = spearmanr(pex, curves[:, -1])
            records.append(
                {
                    "contrast": contrast,
                    "endpoint": endpoint,
                    "day": 21.0,
                    "group": "continuous_baseline_pex_association",
                    "n": len(pex),
                    "median_log2_fold_change": np.nan,
                    "spearman_rho": float(rho),
                    "pvalue": float(pvalue),
                }
            )
    return pd.DataFrame(records), contrasts


def plot(
    grid: np.ndarray,
    contrasts: dict[str, dict[str, np.ndarray]],
    pex: np.ndarray,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": NAVY,
            "text.color": NAVY,
            "xtick.color": NAVY,
            "ytick.color": NAVY,
            "pdf.fonttype": 42,
        }
    )
    lower, upper = np.quantile(pex, [1 / 3, 2 / 3])
    groups = ((pex <= lower, BLUE, "Lower baseline third"), (pex >= upper, ORANGE, "Upper baseline third"))
    panels = (
        ("cy_vs_untreated", "A"),
        ("gvax_increment_vs_cy", "B"),
    )
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.25), sharey=True)
    for ax, (contrast, panel_label) in zip(axes, panels):
        curves = contrasts[contrast]["cd8_treg"]
        for mask, color, label in groups:
            for curve in curves[mask]:
                ax.plot(grid, curve, color=color, alpha=0.12, linewidth=0.65)
            ax.plot(grid, np.median(curves[mask], axis=0), color=color, linewidth=2.2, label=label)
        ax.axhline(0, color="#94A3B8", linewidth=0.8)
        if contrast == "cy_vs_untreated":
            ax.axvline(6, color="#8B5CF6", linestyle=(0, (2, 2)), linewidth=0.8)
            ax.text(
                6,
                0.025,
                "Cy",
                transform=ax.get_xaxis_transform(),
                color="#7C3AED",
                ha="center",
                va="bottom",
                fontsize=7.5,
            )
        else:
            ax.axvline(7, color="#16A085", linestyle=(0, (2, 2)), linewidth=0.8)
            ax.text(
                7,
                0.025,
                "GVAX",
                transform=ax.get_xaxis_transform(),
                color="#0F766E",
                ha="center",
                va="bottom",
                fontsize=7.5,
            )
        ax.set_xlim(0, 21)
        ax.set_xticks([0, 6, 7, 14, 21])
        ax.set_xlabel("Days after diagnosis")
        ax.text(
            0.02,
            0.96,
            panel_label,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=9.5,
            fontweight="bold",
        )
        ax.grid(axis="y", color=GRID, linewidth=0.7)
    axes[0].set_ylabel("Paired CD8/Treg change (log$_2$ fold change)")
    axes[1].legend(frameon=False, loc="upper left", fontsize=7.5)
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.18, top=0.96, wspace=0.12)
    stem = ROOT / "paper/figures/cy_only_biomarker_sensitivity"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def main() -> None:
    output = run_cy_only()
    grid, standard = load_trajectories()
    cy = load_cy_trajectories(grid)
    pex = baseline_pex()
    summary, contrasts = summarize(grid, standard, cy, pex)
    summary_path = OUT / "cy_only_sensitivity.csv"
    summary.to_csv(summary_path, index=False)
    plot(grid, contrasts, pex)
    selection_path = OUT / "longitudinal_biomarker_selection.json"
    with selection_path.open(encoding="utf-8") as stream:
        selection = json.load(stream)
    with SCENARIO.open(encoding="utf-8") as stream:
        cy_scenario = yaml.safe_load(stream)
    gvax_scenario_path = MODEL_ROOT / "scenarios/gvax_neoadjuvant_zheng2022.yaml"
    with gvax_scenario_path.open(encoding="utf-8") as stream:
        gvax_scenario = yaml.safe_load(stream)

    def value(
        contrast: str,
        endpoint: str,
        day: float,
        group: str,
        column: str,
    ) -> float:
        rows = summary.loc[
            (summary.contrast == contrast)
            & (summary.endpoint == endpoint)
            & (summary.day == day)
            & (summary.group == group),
            column,
        ]
        if len(rows) != 1 or not np.isfinite(rows.iloc[0]):
            raise ValueError(
                f"expected one finite {column} for "
                f"{contrast}/{endpoint}/day {day}/{group}"
            )
        return float(rows.iloc[0])

    record = {
        "schema_version": 1,
        "status": "exploratory_counterfactual",
        "population_id": selection["population_id"],
        "n_patients": int(len(pex)),
        "n_per_displayed_third": int(len(pex) // 3),
        "output_cadence_hours": 12,
        "cyclophosphamide_dose_mg": float(
            cy_scenario["dosing"]["cyclophosphamide_dose"]
        ),
        "cyclophosphamide_day": float(
            cy_scenario["dosing"]["cyclophosphamide_schedule"][0]
        ),
        "gvax_day": float(gvax_scenario["dosing"]["GVAX_schedule"][0]),
        "endpoint_day": float(cy_scenario["sim_config"]["stop_time"]),
        "scenario": str(SCENARIO.relative_to(ROOT)),
        "main_display_day21": {
            "lower_pex_third_median_log2_fold_change": value(
                "gvax_cy_vs_untreated", "cd8_treg", 21.0,
                "lower_pex_third", "median_log2_fold_change"
            ),
            "upper_pex_third_median_log2_fold_change": value(
                "gvax_cy_vs_untreated", "cd8_treg", 21.0,
                "upper_pex_third", "median_log2_fold_change"
            ),
        },
        "cy_only_sensitivity": {
            "day7": {
                "cy_vs_untreated_median_log2_fold_change": value(
                    "cy_vs_untreated", "cd8_treg", 7.0, "all",
                    "median_log2_fold_change"
                ),
                "gvax_increment_vs_cy_median_log2_fold_change": value(
                    "gvax_increment_vs_cy", "cd8_treg", 7.0, "all",
                    "median_log2_fold_change"
                ),
            },
            "day21": {
                "cy_vs_untreated_median_log2_fold_change": value(
                    "cy_vs_untreated", "cd8_treg", 21.0, "all",
                    "median_log2_fold_change"
                ),
                "gvax_increment_vs_cy_median_log2_fold_change": value(
                    "gvax_increment_vs_cy", "cd8_treg", 21.0, "all",
                    "median_log2_fold_change"
                ),
                "gvax_increment_lower_pex_third_median_log2_fold_change": value(
                    "gvax_increment_vs_cy", "cd8_treg", 21.0,
                    "lower_pex_third", "median_log2_fold_change"
                ),
                "gvax_increment_upper_pex_third_median_log2_fold_change": value(
                    "gvax_increment_vs_cy", "cd8_treg", 21.0,
                    "upper_pex_third", "median_log2_fold_change"
                ),
                "gvax_increment_baseline_pex_spearman_rho": value(
                    "gvax_increment_vs_cy", "cd8_treg", 21.0,
                    "continuous_baseline_pex_association", "spearman_rho"
                ),
                "gvax_increment_cd8_fraction_baseline_pex_spearman_rho": value(
                    "gvax_increment_vs_cy", "cd8_fraction", 21.0,
                    "continuous_baseline_pex_association", "spearman_rho"
                ),
            },
        },
        "provenance": {
            "selection_record": str(selection_path.relative_to(ROOT)),
            "selection_record_sha256": sha256(selection_path),
            "scenario_sha256": sha256(SCENARIO),
            "gvax_scenario_sha256": sha256(gvax_scenario_path),
            "cy_only_trajectory_sha256": sha256(output),
            "summary_csv": str(summary_path.relative_to(ROOT)),
            "summary_csv_sha256": sha256(summary_path),
        },
        "warning": "Cy-only is a model counterfactual, not a calibrated clinical arm.",
    }
    record_path = OUT / "cy_only_sensitivity_summary.json"
    record_path.write_text(json.dumps(record, indent=2) + "\n")
    print(f"simulated {len(pex)} paired patients; outputs written under {OUT}")


if __name__ == "__main__":
    main()
