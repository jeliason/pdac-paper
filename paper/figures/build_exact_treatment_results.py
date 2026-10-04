#!/usr/bin/env python3
"""Build the treatment figure and tables from exact paired QSP simulations."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp" / "cache"))
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib  # noqa: E402

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import PercentFormatter  # noqa: E402

from paper.figures.exact_treatment_analysis import (  # noqa: E402
    ARM_LABELS,
    ARM_SCENARIOS,
    CONVERGENCE_SIZES,
    ENDPOINTS,
    POSTERIOR_INTERVAL,
    convergence_record,
    load_campaign,
    posterior_interval,
    sha256,
    summarize_population_prefix,
)
from scripts.check_posterior_status import require_ready  # noqa: E402


PAPER = ROOT / "paper"
BLUE = "#1769C2"
ORANGE = "#E67E22"
GREEN = "#16856B"
RED = "#C44E52"
GRAY = "#6E7781"
ARM_COLORS = {"untreated": GRAY, "gvax": BLUE, "nivo": ORANGE}
ENDPOINT_LABELS = {
    "tumor_volume_ml": "Tumor volume (mL)",
    "cd8_fraction": "Tumor CD8 fraction",
    "treg_fraction": "Tumor Treg fraction",
    "exhausted_cd8_fraction": "Exhausted CD8 fraction",
    "cd8_treg_ratio": "CD8/Treg balance",
    "progenitor_exhausted_fraction_of_cd8": "Progenitor-exhausted fraction of CD8",
    "terminally_exhausted_fraction_of_cd8": "Terminally exhausted fraction of CD8",
    "m1_m2_ratio": "M1/M2 ratio",
    "cdc_density_cells_per_ml": "cDC density (cells/mL)",
    "mature_cdc_fraction": "Mature cDC fraction",
    "collagen_volume_fraction": "Collagen volume fraction",
    "icaf_fraction_of_caf": "iCAF fraction of CAFs",
}
PRIMARY_ENDPOINTS = (
    "cd8_fraction",
    "treg_fraction",
    "exhausted_cd8_fraction",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--patient-index",
        type=Path,
        default=ROOT / "artifacts" / "exact_treatment_pool" / "patient_index.csv",
    )
    parser.add_argument(
        "--pool-meta",
        type=Path,
        default=ROOT / "artifacts" / "exact_treatment_pool" / "pool_meta.json",
    )
    parser.add_argument(
        "--reduced-dir",
        type=Path,
        default=ROOT / "artifacts" / "exact_treatment_reduced",
    )
    parser.add_argument(
        "--figure",
        type=Path,
        default=PAPER / "figures" / "treatment_response.pdf",
    )
    parser.add_argument(
        "--numbers",
        type=Path,
        default=PAPER / "exact_treatment_numbers.json",
    )
    parser.add_argument(
        "--manuscript-numbers",
        type=Path,
        default=PAPER / "numbers.json",
        help="posterior results record in which stale emulator treatment fields are retired",
    )
    parser.add_argument(
        "--endpoint-table",
        type=Path,
        default=PAPER / "tables" / "exact_treatment_summary.tex",
    )
    parser.add_argument(
        "--sensitivity-table",
        type=Path,
        default=PAPER / "tables" / "response_threshold_sensitivity.tex",
    )
    parser.add_argument(
        "--convergence-table",
        type=Path,
        default=PAPER / "tables" / "exact_treatment_convergence.tex",
    )
    return parser.parse_args()


def interval_record(values: np.ndarray) -> dict[str, float]:
    interval = posterior_interval(values)
    return dict(zip(("posterior_q05", "posterior_median", "posterior_q95"), map(float, interval)))


def build_record(
    summary: dict[str, object],
    convergence: dict[str, object],
    provenance: dict[str, object],
    release: dict[str, object],
    analysis_counts: dict[str, object],
) -> dict[str, object]:
    endpoint_record = {}
    for endpoint, arms in summary["endpoints"].items():
        endpoint_record[endpoint] = {
            arm: {
                label: interval_record(values[:, index])
                for index, label in enumerate(("q10", "median", "q90"))
            }
            for arm, values in arms.items()
        }
    contrast_record = {}
    for contrast, values in summary["contrast_quantiles"].items():
        contrast_record[contrast] = {
            "patient_quantiles": {
                label: interval_record(values[:, index])
                for index, label in enumerate(("q10", "median", "q90"))
            },
            "response_categories": {
                threshold: {
                    label: interval_record(categories[:, index])
                    for index, label in enumerate(
                        ("unfavorable", "neutral", "favorable")
                    )
                }
                for threshold, categories in summary["response_categories"][contrast].items()
            },
        }
    diagnosis_change_record = {
        arm: {
            label: {
                "posterior_mean": float(np.mean(values[:, index])),
                **interval_record(values[:, index]),
            }
            for index, label in enumerate(("decreased", "within_20pct", "increased"))
        }
        for arm, values in summary["diagnosis_change_categories"].items()
    }
    return {
        "schema_version": 1,
        "status": "exact_qsp_treatment_analysis",
        "posterior_release": release,
        "population_size_per_draw": int(summary["population_size"]),
        "n_posterior_populations": len(summary["population_ids"]),
        "provenance": provenance,
        "endpoint_patient_quantiles": endpoint_record,
        "paired_cd8_treg_log2_fold_change": contrast_record,
        "cd8_treg_change_from_diagnosis_20pct": diagnosis_change_record,
        "convergence": convergence,
        "analysis_counts": analysis_counts,
    }


def count_analysis_rows(frame) -> dict[str, object]:
    """Count mutually exclusive exclusions and common-complete patient rows."""
    statuses = np.column_stack(
        [frame[f"status__{arm}"].to_numpy() for arm in ARM_SCENARIOS]
    )
    diagnosis_window = np.any(np.isin(statuses, (4, 5)), axis=1)
    integration_failure = np.any(statuses == 1, axis=1)
    if np.any(diagnosis_window & integration_failure):
        raise ValueError("exact status categories unexpectedly overlap")
    status_ok = np.all(statuses == 0, axis=1)
    finite = np.logical_and.reduce(
        [
            np.isfinite(frame[f"{endpoint}__{arm}"].to_numpy(dtype=float))
            for endpoint in ENDPOINTS
            for arm in ARM_SCENARIOS
        ]
    )
    unclassified_status = ~(diagnosis_window | integration_failure | status_ok)
    if np.any(unclassified_status):
        values = np.unique(statuses[unclassified_status])
        raise ValueError(f"unclassified exact status codes: {values.tolist()}")
    complete = status_ok & finite
    complete_by_population = (
        frame.assign(_complete=complete)
        .groupby("population_id")["_complete"]
        .sum()
        .to_numpy(dtype=int)
    )
    return {
        "sampled_patient_rows": int(len(frame)),
        "diagnosis_window_rejections": int(diagnosis_window.sum()),
        "integration_failure_rejections": int(integration_failure.sum()),
        "nonfinite_endpoint_rejections": int((status_ok & ~finite).sum()),
        "common_complete_rows": int(complete.sum()),
        "complete_patients_per_population": {
            "minimum": int(complete_by_population.min()),
            "median": float(np.median(complete_by_population)),
            "maximum": int(complete_by_population.max()),
        },
    }


def set_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.2,
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
        }
    )


def clean_axis(ax, grid_axis="x") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis=grid_axis, color="#E8EBEF", linewidth=0.7, zorder=0)
    ax.tick_params(width=0.7)


def draw_arm_intervals(ax, arms: dict[str, np.ndarray]) -> None:
    offsets = {"untreated": 0.18, "gvax": 0.0, "nivo": -0.18}
    y = np.arange(3)[::-1]
    for arm in ARM_SCENARIOS:
        interval = posterior_interval(arms[arm])
        errors = np.vstack((interval[1] - interval[0], interval[2] - interval[1]))
        ax.errorbar(
            interval[1],
            y + offsets[arm],
            xerr=errors,
            fmt="o",
            markersize=3.8,
            linewidth=1.4,
            color=ARM_COLORS[arm],
            label=ARM_LABELS[arm],
            zorder=3,
        )


def figure_treatment(summary: dict[str, object], output: Path) -> None:
    output = Path(output)
    set_style()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    panel_titles = {
        "cd8_fraction": "CD8 T cells",
        "treg_fraction": "Regulatory T cells",
        "exhausted_cd8_fraction": "Exhausted CD8 T cells",
    }
    for number, (ax, endpoint) in enumerate(zip(axes.flat[:3], PRIMARY_ENDPOINTS)):
        draw_arm_intervals(ax, summary["endpoints"][endpoint])
        ax.set_yticks((2, 1, 0), ("q10", "median", "q90"))
        ax.set_ylim(-0.45, 2.45)
        ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        ax.tick_params(axis="y", length=0)
        ax.set_title(panel_titles[endpoint], loc="left", pad=3, color=BLUE)
        ax.text(-0.11, 1.02, "ABC"[number], transform=ax.transAxes, fontweight="bold", fontsize=10)
        clean_axis(ax)
    axes[0, 0].legend(frameon=False, loc="upper right", handletextpad=0.35)

    ax = axes[1, 1]
    arm_order = ("untreated", "gvax", "nivo")
    arm_tick_labels = ("Untreated", "GVAX\n+ Cy", "GVAX + Cy\n+ nivolumab")
    category_labels = ("Decrease", "Within 20%", "Increase")
    category_colors = (RED, "#A0A6AD", GREEN)
    bottoms = np.zeros(len(arm_order))
    fractions_by_arm = np.asarray(
        [
            np.mean(summary["diagnosis_change_categories"][arm], axis=0)
            for arm in arm_order
        ]
    )
    for index, (category, color) in enumerate(zip(category_labels, category_colors)):
        widths = fractions_by_arm[:, index]
        ax.bar(
            np.arange(len(arm_order)),
            widths,
            width=0.62,
            bottom=bottoms,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            label=category,
            zorder=3,
        )
        for x, (bottom, width) in enumerate(zip(bottoms, widths)):
            if width >= 0.045:
                ax.text(
                    x,
                    bottom + width / 2,
                    f"{100 * width:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=7,
                    color="white" if color in (RED, GREEN) else "#202124",
                )
        bottoms += widths
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0, 1.2)
    ax.set_xticks(np.arange(3), arm_tick_labels)
    ax.tick_params(axis="x", length=0, labelsize=7)
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_yticks((0, 0.25, 0.5, 0.75, 1.0))
    ax.set_ylabel("Patient fraction")
    ax.set_title("CD8/Treg change from diagnosis", loc="left", pad=3)
    ax.legend(frameon=False, loc="upper center", ncol=3, fontsize=6.5)
    ax.text(-0.11, 1.02, "D", transform=ax.transAxes, fontweight="bold", fontsize=10)
    clean_axis(ax, "y")

    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.08, top=0.95, hspace=0.52, wspace=0.34)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


def format_interval(values: np.ndarray, percent: bool = False) -> str:
    interval = posterior_interval(values)
    factor = 100 if percent else 1
    precision = ".1f" if percent else ".3g"
    return (
        f"{factor * interval[1]:{precision}} "
        f"({factor * interval[0]:{precision}}--{factor * interval[2]:{precision}})"
    )


def write_endpoint_table(summary: dict[str, object], path: Path) -> None:
    percentage = {
        "cd8_fraction",
        "treg_fraction",
        "exhausted_cd8_fraction",
        "progenitor_exhausted_fraction_of_cd8",
        "terminally_exhausted_fraction_of_cd8",
        "mature_cdc_fraction",
        "collagen_volume_fraction",
        "icaf_fraction_of_caf",
    }
    lines = [
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3pt}",
        r"\begin{longtable}{>{\raggedright\arraybackslash}p{4.2cm}>{\raggedright\arraybackslash}p{3.65cm}>{\raggedright\arraybackslash}p{3.65cm}>{\raggedright\arraybackslash}p{3.65cm}}",
        r"\caption{Full-QSP day-21 treatment endpoint inventory. Entries are posterior medians (90\% intervals) of the within-population patient median.}\label{tab:exact-treatment-summary}\\",
        r"\toprule",
        r"Endpoint & Untreated & GVAX + Cy & + nivolumab \\",
        r"\midrule",
        r"\endfirsthead",
        r"\toprule",
        r"Endpoint & Untreated & GVAX + Cy & + nivolumab \\",
        r"\midrule",
        r"\endhead",
    ]
    for endpoint in ENDPOINTS:
        arms = summary["endpoints"][endpoint]
        if endpoint == "cdc_density_cells_per_ml":
            values = []
            for arm in ARM_SCENARIOS:
                interval = posterior_interval(arms[arm][:, 1]) / 1e5
                values.append(
                    f"${interval[1]:.3g}\\,({interval[0]:.3g}--"
                    f"{interval[2]:.3g})\\times10^5$"
                )
        else:
            values = [
                format_interval(arms[arm][:, 1], endpoint in percentage)
                for arm in ARM_SCENARIOS
            ]
        label = ENDPOINT_LABELS[endpoint].replace("%", r"\%")
        if endpoint in percentage:
            label += r" (\%)"
        lines.append(f"{label} & " + " & ".join(values) + r" \\")
    lines.extend((r"\bottomrule", r"\end{longtable}"))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def write_sensitivity_table(summary: dict[str, object], path: Path) -> None:
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Sensitivity of paired CD8/Treg response categories to the practical-change threshold. Entries are posterior-median patient percentages with 90\% posterior intervals.}",
        r"\label{tab:response-threshold-sensitivity}",
        r"\begin{tabular}{llrrr}",
        r"\toprule",
        r"Contrast & Threshold & Unfavorable & Neutral & Favorable \\",
        r"\midrule",
    ]
    contrast_labels = {
        "gvax_vs_untreated": "GVAX vs untreated",
        "nivo_vs_gvax": "Nivolumab vs GVAX",
    }
    for contrast, categories in summary["response_categories"].items():
        for threshold in ("10pct", "20pct", "50pct"):
            values = categories[threshold]
            cells = [format_interval(values[:, index], percent=True) for index in range(3)]
            lines.append(
                f"{contrast_labels[contrast]} & {threshold[:-3]}\\% & "
                + " & ".join(cells)
                + r" \\"
            )
    lines.extend((r"\bottomrule", r"\end{tabular}", r"\end{table}"))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def write_convergence_table(convergence: dict[str, object], path: Path) -> None:
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Virtual-patient sample-size check for the full-QSP paired treatment analysis. Treatment contrasts and response-category fractions were recalculated using nested subsets of 125, 250, and 500 sampled patients per posterior population. Complete is the minimum number of common successful patients across reported endpoints and posterior populations. Contrast and response entries are posterior medians.}",
        r"\label{tab:exact-treatment-convergence}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{tabular}{rrrrrrrrrr}",
        r"\toprule",
        r"Patients & Complete & $\Delta_G$ & $U_G$ & $N_G$ & $F_G$ & $\Delta_N$ & $U_N$ & $N_N$ & $F_N$ \\",
        r"\midrule",
    ]
    for size in sorted(convergence, key=int):
        record = convergence[size]
        complete = min(record["minimum_complete_patients"].values())
        cells = [size, str(complete)]
        for contrast in ("gvax_vs_untreated", "nivo_vs_gvax"):
            cells.append(f'{record["contrast_patient_median"][contrast]:.3f}')
            fractions = record["response_fraction_20pct"][contrast]
            cells.extend(
                f'{100 * fractions[label]:.1f}\\%'
                for label in ("unfavorable", "neutral", "favorable")
            )
        lines.append(" & ".join(cells) + r" \\")
    lines.extend(
        (
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{table}",
            r"\noindent $U$, $N$, and $F$: unfavorable, neutral, and favorable patient fractions under the 20\% threshold; subscripts identify the paired contrast.",
        )
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def main() -> None:
    release = require_ready()
    args = parse_args()
    frame, provenance = load_campaign(
        args.patient_index, args.reduced_dir, args.pool_meta
    )
    pool_fit_tag = provenance["pool_meta"].get("fit_tag")
    if pool_fit_tag != release["fit_tag"]:
        raise SystemExit(
            f"exact pool fit tag {pool_fit_tag!r} does not match released posterior "
            f"{release['fit_tag']!r}"
        )
    sizes = tuple(provenance["pool_meta"].get("nested_convergence_sizes", CONVERGENCE_SIZES))
    summaries = {size: summarize_population_prefix(frame, size) for size in sizes}
    final_size = max(sizes)
    final = summaries[final_size]
    convergence = convergence_record(summaries)

    figure_treatment(final, args.figure)
    write_endpoint_table(final, args.endpoint_table)
    write_sensitivity_table(final, args.sensitivity_table)
    write_convergence_table(convergence, args.convergence_table)
    analysis_counts = count_analysis_rows(frame)
    record = build_record(final, convergence, provenance, release, analysis_counts)
    args.numbers.parent.mkdir(parents=True, exist_ok=True)
    args.numbers.write_text(json.dumps(record, indent=2) + "\n")
    manuscript_numbers = json.loads(args.manuscript_numbers.read_text())
    manuscript_numbers.pop("treated_patient_quantiles", None)
    manuscript_numbers.pop("incremental_nivolumab_cd8_treg_log2_fold_change", None)
    manuscript_numbers["limitations"] = [
        limitation
        for limitation in manuscript_numbers.get("limitations", [])
        if "untreated day-21 immune readouts" not in limitation
    ]
    manuscript_numbers["treatment_analysis"] = {
        "status": "exact_qsp_treatment_analysis",
        "numerical_record": str(args.numbers.relative_to(ROOT)),
        "sha256": sha256(args.numbers),
        "campaign_tag": provenance["reduction_summary"]["campaign_tag"],
        "population_size_per_draw": int(final["population_size"]),
        "n_posterior_populations": len(final["population_ids"]),
    }
    args.manuscript_numbers.write_text(json.dumps(manuscript_numbers, indent=2) + "\n")
    print(
        "saved exact treatment outputs:\n  "
        + "\n  ".join(
            map(
                str,
                (
                    args.figure,
                    args.endpoint_table,
                    args.sensitivity_table,
                    args.convergence_table,
                    args.numbers,
                ),
            )
        )
    )


if __name__ == "__main__":
    main()
