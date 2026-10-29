#!/usr/bin/env python3
"""Build the main-text biomarker-stratified longitudinal treatment figure.

The trajectories are an illustrative subset from one representative posterior
population.  Posterior-wide evidence for the association is reported by the
baseline-response analysis; this plot is intended to show its longitudinal
form without implying clinical biomarker validation.
"""

from __future__ import annotations

import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp/cache"))
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

from paper.figures.longitudinal_biomarker.build_trajectories import (  # noqa: E402
    DATA,
    load_trajectories,
)


NAVY = "#263449"
GRAY = "#64748B"
LOW = "#4C78A8"
HIGH = "#D55E00"
NO_EFFECT = "#94A3B8"


def load_baseline_pex(sample_indices: np.ndarray) -> np.ndarray:
    baseline = pd.read_parquet(
        ROOT / "artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet",
        columns=["sample_index", "progenitor_exhausted_fraction_of_cd8@0"],
    )
    selected = pd.DataFrame({"sample_index": sample_indices}).merge(
        baseline, on="sample_index", how="left", validate="one_to_one"
    )
    values = selected["progenitor_exhausted_fraction_of_cd8@0"].to_numpy(float)
    if not np.all(np.isfinite(values)):
        raise ValueError("missing baseline progenitor-exhausted CD8 values")
    return values


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelcolor": NAVY,
            "text.color": NAVY,
            "xtick.color": NAVY,
            "ytick.color": NAVY,
            "pdf.fonttype": 42,
        }
    )

    grid, trajectories = load_trajectories()
    gvax_effect = np.log2(
        trajectories["gvax"]["cd8_treg"] / trajectories["untreated"]["cd8_treg"]
    )
    samples = (
        pd.read_parquet(DATA / "gvax.parquet", columns=["sample_index"])
        .sort_values("sample_index")
        .sample_index.to_numpy(np.int64)
    )
    baseline_pex = load_baseline_pex(samples)
    lower_cutoff, upper_cutoff = np.quantile(baseline_pex, [1 / 3, 2 / 3])
    groups = (
        (baseline_pex <= lower_cutoff, LOW, "Lower baseline third"),
        (baseline_pex >= upper_cutoff, HIGH, "Upper baseline third"),
    )

    fig, ax = plt.subplots(figsize=(6.8, 3.8))
    for mask, color, label in groups:
        for curve in gvax_effect[mask]:
            ax.plot(grid, curve, color=color, alpha=0.16, linewidth=0.75)
        ax.plot(
            grid,
            np.median(gvax_effect[mask], axis=0),
            color=color,
            linewidth=2.5,
            label=label,
            zorder=4,
        )

    ax.axhline(0, color=NO_EFFECT, linewidth=0.9, zorder=0)
    ax.axvline(6, color="#8B5CF6", linestyle=(0, (2, 2)), linewidth=0.9, zorder=0)
    ax.axvline(7, color="#16A085", linestyle=(0, (2, 2)), linewidth=0.9, zorder=0)
    ax.text(
        6,
        0.025,
        "Cy",
        transform=ax.get_xaxis_transform(),
        color="#7C3AED",
        ha="center",
        va="bottom",
        fontsize=8,
    )
    ax.text(
        7,
        0.025,
        "GVAX",
        transform=ax.get_xaxis_transform(),
        color="#0F766E",
        ha="center",
        va="bottom",
        fontsize=8,
    )
    ax.set_xlim(0, 21)
    ax.set_ylim(-1.0, 3.75)
    ax.set_xticks([0, 3, 6, 7, 10, 14, 21])
    ax.set_xlabel("Days after diagnosis")
    ax.set_ylabel("GVAX + Cy change in CD8/Treg\n(log$_2$ fold change versus untreated)")
    ax.yaxis.set_major_formatter(
        FuncFormatter(lambda value, _: "0" if value == 0 else f"{value:+.0f}")
    )
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.7)
    ax.legend(frameon=False, loc="upper left", title="Progenitor-exhausted CD8 fraction")
    fig.subplots_adjust(left=0.15, right=0.98, top=0.96, bottom=0.17)

    stem = ROOT / "paper/figures/baseline_biomarker_trajectories"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)

    day21 = gvax_effect[:, -1]
    low_median = float(np.median(day21[baseline_pex <= lower_cutoff]))
    high_median = float(np.median(day21[baseline_pex >= upper_cutoff]))
    print(
        f"wrote {stem.name}.*; day-21 median log2 effects: "
        f"lower third {low_median:.2f}, upper third {high_median:.2f}"
    )


if __name__ == "__main__":
    main()
