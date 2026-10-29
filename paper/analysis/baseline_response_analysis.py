#!/usr/bin/env python3
"""Analyze baseline phenotypes associated with paired treatment remodeling.

The analysis operates on the released exact-QSP patient pool.  Associations
are calculated separately within each posterior population, then summarized
across the 100 posterior populations.  This avoids pooling posterior draws as
independent patients and keeps posterior-population uncertainty visible.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp" / "cache"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from paper.figures.exact_treatment_analysis import ARM_SCENARIOS, load_campaign  # noqa: E402


FEATURES = {
    "cd8_treg_ratio": "CD8/Treg balance",
    "progenitor_exhausted_fraction_of_cd8": "Progenitor-exhausted CD8 fraction",
    "terminally_exhausted_fraction_of_cd8": "Terminally exhausted CD8 fraction",
    "m1_m2_ratio": "M1/M2 ratio",
    "mature_cdc_fraction": "Mature cDC fraction",
    "collagen_volume_fraction": "Collagen fraction",
    "icaf_fraction_of_caf": "iCAF fraction of CAFs",
}
PRIMARY_OUTCOMES = {
    "gvax_cd8_treg_log2_fc": "GVAX + Cy vs untreated",
    "nivo_cd8_treg_log2_fc": "Added nivolumab vs GVAX + Cy",
}
COMPONENT_OUTCOMES = {
    "gvax_cd8_log2_fc": "GVAX: CD8 fraction",
    "gvax_treg_log2_fc": "GVAX: Treg fraction",
    "gvax_exhausted_log2_fc": "GVAX: exhausted-CD8 fraction",
    "nivo_cd8_log2_fc": "Nivolumab: CD8 fraction",
    "nivo_treg_log2_fc": "Nivolumab: Treg fraction",
    "nivo_exhausted_log2_fc": "Nivolumab: exhausted-CD8 fraction",
}
POSTERIOR_QUANTILES = (0.05, 0.50, 0.95)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def log2_ratio(numerator: pd.Series, denominator: pd.Series) -> np.ndarray:
    return np.log2(numerator.to_numpy(dtype=float) / denominator.to_numpy(dtype=float))


def load_analysis_frame() -> tuple[pd.DataFrame, dict[str, object]]:
    frame, provenance = load_campaign(
        ROOT / "artifacts/exact_treatment_pool/patient_index.csv",
        ROOT / "artifacts/exact_treatment_reduced",
        ROOT / "artifacts/exact_treatment_pool/pool_meta.json",
    )
    baseline_path = (
        ROOT
        / "artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet"
    )
    baseline_columns = ["sample_index", "status"] + [
        f"{feature}@0" for feature in FEATURES
    ]
    baseline = pd.read_parquet(baseline_path, columns=baseline_columns).rename(
        columns={
            "status": "status__baseline",
            **{f"{feature}@0": f"baseline__{feature}" for feature in FEATURES},
        }
    )
    frame = frame.merge(baseline, on="sample_index", how="left", validate="many_to_one")

    valid = np.array(frame["status__baseline"] == 0, dtype=bool, copy=True)
    required_endpoints = (
        "cd8_treg_ratio",
        "cd8_fraction",
        "treg_fraction",
        "exhausted_cd8_fraction",
    )
    for arm in ARM_SCENARIOS:
        valid = valid & np.asarray(frame[f"status__{arm}"] == 0, dtype=bool)
        for endpoint in required_endpoints:
            values = frame[f"{endpoint}__{arm}"].to_numpy(dtype=float)
            valid = valid & np.isfinite(values) & (values > 0)
    for feature in FEATURES:
        valid = valid & np.isfinite(
            frame[f"baseline__{feature}"].to_numpy(dtype=float)
        )
    frame = frame.loc[valid].copy()

    frame["gvax_cd8_treg_log2_fc"] = log2_ratio(
        frame["cd8_treg_ratio__gvax"], frame["cd8_treg_ratio__untreated"]
    )
    frame["nivo_cd8_treg_log2_fc"] = log2_ratio(
        frame["cd8_treg_ratio__nivo"], frame["cd8_treg_ratio__gvax"]
    )
    for prefix, numerator, denominator in (
        ("gvax", "gvax", "untreated"),
        ("nivo", "nivo", "gvax"),
    ):
        for short, endpoint in (
            ("cd8", "cd8_fraction"),
            ("treg", "treg_fraction"),
            ("exhausted", "exhausted_cd8_fraction"),
        ):
            frame[f"{prefix}_{short}_log2_fc"] = log2_ratio(
                frame[f"{endpoint}__{numerator}"],
                frame[f"{endpoint}__{denominator}"],
            )

    counts = frame.groupby("population_id").size()
    if len(counts) != 100 or counts.min() < 50:
        raise ValueError(
            "analysis requires all 100 posterior populations with at least 50 complete patients"
        )
    provenance.update(
        {
            "baseline_file_sha256": sha256(baseline_path),
            "common_complete_assignments": int(len(frame)),
            "unique_sample_indices": int(frame["sample_index"].nunique()),
            "complete_assignments_per_population": {
                "minimum": int(counts.min()),
                "median": float(counts.median()),
                "maximum": int(counts.max()),
            },
        }
    )
    return frame, provenance


def summarize(values: np.ndarray) -> dict[str, float]:
    values = np.asarray(values, dtype=float)
    q05, median, q95 = np.quantile(values, POSTERIOR_QUANTILES)
    fraction_positive = float(np.mean(values > 0))
    fraction_negative = float(np.mean(values < 0))
    return {
        "q05": float(q05),
        "median": float(median),
        "q95": float(q95),
        "fraction_positive": fraction_positive,
        "fraction_negative": fraction_negative,
        "sign_consistency": max(fraction_positive, fraction_negative),
        "direction": "positive" if fraction_positive >= fraction_negative else "negative",
    }


def population_spearman(frame: pd.DataFrame, outcome: str, feature: str) -> pd.Series:
    return frame.groupby("population_id", sort=True).apply(
        lambda group: group[f"baseline__{feature}"].corr(
            group[outcome], method="spearman"
        ),
        include_groups=False,
    )


def partial_rank_coefficients(
    frame: pd.DataFrame, outcome: str
) -> dict[str, np.ndarray]:
    rows = []
    for _, group in frame.groupby("population_id", sort=True):
        x = np.column_stack(
            [rankdata(group[f"baseline__{feature}"]) for feature in FEATURES]
        )
        y = rankdata(group[outcome])
        x = (x - x.mean(axis=0)) / x.std(axis=0, ddof=1)
        y = (y - y.mean()) / y.std(ddof=1)
        design = np.column_stack((np.ones(len(group)), x))
        rows.append(np.linalg.lstsq(design, y, rcond=None)[0][1:])
    matrix = np.asarray(rows)
    return {
        feature: matrix[:, index] for index, feature in enumerate(FEATURES)
    }


def rank_biserial_top_bottom(
    frame: pd.DataFrame, outcome: str, feature: str
) -> np.ndarray:
    effects = []
    for _, group in frame.groupby("population_id", sort=True):
        lower, upper = group[outcome].quantile((0.20, 0.80))
        low = group[outcome] <= lower
        high = group[outcome] >= upper
        values = pd.concat(
            (
                group.loc[low, f"baseline__{feature}"],
                group.loc[high, f"baseline__{feature}"],
            ),
            ignore_index=True,
        ).to_numpy(dtype=float)
        high_mask = np.r_[np.zeros(low.sum(), dtype=bool), np.ones(high.sum(), dtype=bool)]
        ranks = rankdata(values)
        n_high = int(high_mask.sum())
        n_low = int((~high_mask).sum())
        u_high = ranks[high_mask].sum() - n_high * (n_high + 1) / 2
        effects.append(2 * u_high / (n_high * n_low) - 1)
    return np.asarray(effects)


def build_association_tables(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    unique = frame.drop_duplicates(("population_id", "sample_index"), keep="first")
    association_rows = []
    contrast_rows = []
    for outcome, outcome_label in PRIMARY_OUTCOMES.items():
        partial = partial_rank_coefficients(frame, outcome)
        for feature, feature_label in FEATURES.items():
            for analysis_frame, estimand in (
                (frame, "marginal_spearman_weighted_assignments"),
                (unique, "marginal_spearman_unique_vectors"),
            ):
                record = summarize(
                    population_spearman(analysis_frame, outcome, feature).to_numpy()
                )
                association_rows.append(
                    {
                        "outcome": outcome,
                        "outcome_label": outcome_label,
                        "feature": feature,
                        "feature_label": feature_label,
                        "estimand": estimand,
                        **record,
                    }
                )
            association_rows.append(
                {
                    "outcome": outcome,
                    "outcome_label": outcome_label,
                    "feature": feature,
                    "feature_label": feature_label,
                    "estimand": "multivariable_partial_rank_coefficient",
                    **summarize(partial[feature]),
                }
            )
            contrast_rows.append(
                {
                    "outcome": outcome,
                    "outcome_label": outcome_label,
                    "feature": feature,
                    "feature_label": feature_label,
                    "contrast": "top_vs_bottom_within_population_response_quintile",
                    **summarize(rank_biserial_top_bottom(frame, outcome, feature)),
                }
            )
    return pd.DataFrame(association_rows), pd.DataFrame(contrast_rows)


def build_component_table(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for outcome, outcome_label in COMPONENT_OUTCOMES.items():
        for feature, feature_label in FEATURES.items():
            rows.append(
                {
                    "outcome": outcome,
                    "outcome_label": outcome_label,
                    "feature": feature,
                    "feature_label": feature_label,
                    "estimand": "marginal_spearman_weighted_assignments",
                    **summarize(population_spearman(frame, outcome, feature).to_numpy()),
                }
            )
    return pd.DataFrame(rows)


def build_nivolumab_threshold_table(frame: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for percent in (10, 20):
        cutoff = np.log2(1 + percent / 100)
        fractions = frame.groupby("population_id")["nivo_cd8_treg_log2_fc"].apply(
            lambda values: float(np.mean(values > cutoff))
        )
        counts = frame.groupby("population_id")["nivo_cd8_treg_log2_fc"].apply(
            lambda values: int(np.sum(values > cutoff))
        )
        q05, median, q95 = np.quantile(fractions, POSTERIOR_QUANTILES)
        rows.append(
            {
                "threshold_percent": percent,
                "q05_patient_fraction": float(q05),
                "median_patient_fraction": float(median),
                "q95_patient_fraction": float(q95),
                "populations_with_any_responder": int(np.sum(counts > 0)),
                "populations_with_at_least_five_responders": int(np.sum(counts >= 5)),
                "maximum_responders_in_one_population": int(counts.max()),
            }
        )
    return pd.DataFrame(rows)


def plot_associations(associations: pd.DataFrame, path: Path) -> None:
    features = list(FEATURES)
    outcomes = list(PRIMARY_OUTCOMES)
    estimands = (
        "marginal_spearman_weighted_assignments",
        "multivariable_partial_rank_coefficient",
    )
    titles = ("Marginal within-population Spearman correlation", "Adjusted rank coefficient")
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.8), constrained_layout=True)
    cmap = plt.get_cmap("RdBu_r")
    for ax, estimand, title in zip(axes, estimands, titles):
        subset = associations.loc[associations.estimand == estimand]
        median = np.empty((len(features), len(outcomes)))
        consistency = np.empty_like(median)
        for row, feature in enumerate(features):
            for column, outcome in enumerate(outcomes):
                match = subset.loc[
                    (subset.feature == feature) & (subset.outcome == outcome)
                ].iloc[0]
                median[row, column] = match["median"]
                consistency[row, column] = match["sign_consistency"]
        image = ax.imshow(median, cmap=cmap, vmin=-0.7, vmax=0.7, aspect="auto")
        for row in range(len(features)):
            for column in range(len(outcomes)):
                color = "white" if abs(median[row, column]) >= 0.38 else "#263449"
                ax.text(
                    column,
                    row,
                    f"{median[row, column]:+.2f}\n{100 * consistency[row, column]:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=color,
                )
        ax.set_xticks(range(len(outcomes)), ["GVAX + Cy", "+ nivolumab"])
        ax.set_yticks(range(len(features)), [FEATURES[feature] for feature in features])
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    colorbar = fig.colorbar(image, ax=axes, shrink=0.82, pad=0.02)
    colorbar.set_label("Association with larger CD8/Treg response")
    fig.suptitle(
        "Baseline phenotypes associated with paired immune remodeling",
        fontsize=15,
        fontweight="bold",
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220)
    fig.savefig(path.with_suffix(".svg"))
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    frame, provenance = load_analysis_frame()
    associations, responder_contrasts = build_association_tables(frame)
    components = build_component_table(frame)
    nivolumab_thresholds = build_nivolumab_threshold_table(frame)

    associations.to_csv(OUT / "baseline_response_associations.csv", index=False)
    responder_contrasts.to_csv(
        OUT / "baseline_response_responder_contrasts.csv", index=False
    )
    components.to_csv(OUT / "baseline_response_component_associations.csv", index=False)
    nivolumab_thresholds.to_csv(
        OUT / "baseline_response_nivolumab_thresholds.csv", index=False
    )
    plot_associations(
        associations, ROOT / "paper/figures/baseline_response_associations.png"
    )

    marginal = associations.loc[
        associations.estimand == "marginal_spearman_weighted_assignments"
    ]
    adjusted = associations.loc[
        associations.estimand == "multivariable_partial_rank_coefficient"
    ]
    summary = {
        "schema_version": 1,
        "status": "exploratory_model_derived_analysis",
        "response_definition": {
            "gvax": "log2(day-21 CD8/Treg under GVAX + Cy / untreated)",
            "nivolumab": "log2(day-21 CD8/Treg under GVAX + Cy + nivolumab / GVAX + Cy)",
        },
        "provenance": provenance,
        "analysis_counts": {
            "complete_patient_assignments": int(len(frame)),
            "posterior_populations": int(frame.population_id.nunique()),
            "candidate_baseline_features": len(FEATURES),
        },
        "marginal_associations": marginal.to_dict(orient="records"),
        "adjusted_associations": adjusted.to_dict(orient="records"),
        "component_associations": components.to_dict(orient="records"),
        "nivolumab_thresholds": nivolumab_thresholds.to_dict(orient="records"),
        "limitations": [
            "Associations are generated by the calibrated model and are not clinical biomarker validation.",
            "Posterior populations share the same elicited patient-axis covariance construction.",
            "Across-population sign stability, duplicate-removal sensitivity, and multivariable adjustment do not replace simulation under alternative covariance structures.",
            "Both treated arms contributed calibration evidence.",
        ],
    }
    (OUT / "baseline_response_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(
        f"analyzed {len(frame):,} complete patient assignments across "
        f"{frame.population_id.nunique()} posterior populations"
    )
    print(f"outputs written under {OUT}")


if __name__ == "__main__":
    main()
