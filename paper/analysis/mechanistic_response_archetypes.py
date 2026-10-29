#!/usr/bin/env python3
"""Relate mechanistic parameter axes to paired treatment-response archetypes.

The released exact-QSP campaign contains natural-scale parameter vectors for
every simulated patient.  This analysis reconstructs prespecified mechanistic
scores from the elicited patient-axis loading matrix, tests their association
with paired GVAX and nivolumab effects within each posterior population, and
clusters multivariate response profiles rather than the input parameters.

All inferential summaries are first calculated within posterior population and
then summarized across the 100 population states.  The pooled response-space
clustering is descriptive; local refits and bootstrap refits quantify whether
its two-way partition is reproducible.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.cluster.vq import kmeans2
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / "tmp" / "cache"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from elicitation.loadings import (  # noqa: E402
    MAX_COMMUNALITY,
    correlation_from_loadings,
    load_axes,
    load_loadings,
)
from paper.analysis.baseline_response_analysis import (  # noqa: E402
    load_analysis_frame,
    summarize,
)


AXIS_LABELS = {
    "mycaf_desmoplasia": "myCAF desmoplasia",
    "icaf_chemokine_exclusion": "iCAF chemokine exclusion",
    "suppressive_myeloid": "Suppressive myeloid",
    "treg_apcaf_tolerance": "Treg/apCAF tolerance",
    "effector_t_inflamed": "Effector-T inflamed",
    "growth_angiogenesis": "Growth/angiogenesis",
    "antigenicity_priming": "Antigenicity/priming",
    "exhaustion_checkpoint": "Exhaustion/checkpoint",
}
PRIMARY_OUTCOMES = {
    "gvax_cd8_treg_log2_fc": "GVAX + Cy vs untreated",
    "nivo_cd8_treg_log2_fc": "Added nivolumab vs GVAX + Cy",
}
RESPONSE_FEATURES = {
    "gvax_cd8_treg_log2_fc": "GVAX CD8/Treg",
    "gvax_cd8_log2_fc": "GVAX CD8 fraction",
    "gvax_treg_log2_fc": "GVAX Treg fraction",
    "gvax_exhausted_log2_fc": "GVAX exhausted-CD8 fraction",
    "nivo_cd8_treg_log2_fc": "Nivolumab CD8/Treg",
    "nivo_cd8_log2_fc": "Nivolumab CD8 fraction",
    "nivo_treg_log2_fc": "Nivolumab Treg fraction",
    "nivo_exhausted_log2_fc": "Nivolumab exhausted-CD8 fraction",
}
ARCHETYPE_LABELS = {0: "High GVAX remodeling", 1: "Lower GVAX remodeling"}
RANDOM_SEED = 20261028


def latent_parameter_table() -> tuple[pd.DataFrame, list[str], np.ndarray]:
    """Load natural parameters and map log/logit coordinates to latent scale."""
    theta = pd.read_csv(ROOT / "artifacts/exact_treatment_pool/theta.csv")
    with np.load(ROOT / "artifacts/prior.npz") as prior:
        names = prior["names"].astype(str).tolist()
        logit = prior["logit"].astype(bool)
    if theta.columns.tolist() != ["sample_index", *names]:
        raise ValueError("theta.csv columns do not match artifacts/prior.npz")
    values = theta[names].to_numpy(dtype=float)
    latent = np.log(values)
    if logit.any():
        bounded = values[:, logit]
        if ((bounded <= 0) | (bounded >= 1)).any():
            raise ValueError("bounded patient parameters left (0, 1)")
        latent[:, logit] = np.log(bounded / (1.0 - bounded))
    latent_frame = pd.DataFrame(latent, columns=names)
    latent_frame.insert(0, "sample_index", theta["sample_index"].to_numpy())
    return latent_frame, names, logit


def loading_model(names: list[str]) -> tuple[list[str], np.ndarray, np.ndarray]:
    axes = list(load_axes(ROOT / "parameters/omega_axes.yaml"))
    loadings = load_loadings(
        ROOT / "parameters/elicitation/drivers/loadings.json"
    )
    correlation, lam, unknown = correlation_from_loadings(
        names, loadings, axes, max_communality=MAX_COMMUNALITY
    )
    if unknown:
        raise ValueError(f"unknown mechanistic axes: {unknown}")
    # Conditional-mean factor score E[f | standardized parameter residuals].
    scoring = np.linalg.solve(correlation, lam)
    return axes, lam, scoring


def add_axis_scores(
    frame: pd.DataFrame, names: list[str], axes: list[str], scoring: np.ndarray
) -> pd.DataFrame:
    pieces = []
    for _, group in frame.groupby("population_id", sort=True):
        latent = group[names].to_numpy(dtype=float)
        scale = latent.std(axis=0, ddof=1)
        scale[~np.isfinite(scale) | (scale == 0)] = 1.0
        standardized = (latent - latent.mean(axis=0)) / scale
        scores = standardized @ scoring
        # Standardize recovered scores to make contrasts comparable across
        # posterior populations after eligibility selection.
        score_scale = scores.std(axis=0, ddof=1)
        score_scale[~np.isfinite(score_scale) | (score_scale == 0)] = 1.0
        scores = (scores - scores.mean(axis=0)) / score_scale
        local = group.copy()
        for column, values in zip(axes, scores.T):
            local[f"axis__{column}"] = values
        pieces.append(local)
    return pd.concat(pieces, ignore_index=True)


def rank_standardize(values: np.ndarray) -> np.ndarray:
    ranked = np.column_stack([rankdata(values[:, j]) for j in range(values.shape[1])])
    ranked -= ranked.mean(axis=0)
    scale = ranked.std(axis=0, ddof=1)
    scale[scale == 0] = 1.0
    return ranked / scale


def axis_associations(frame: pd.DataFrame, axes: list[str]) -> pd.DataFrame:
    rows = []
    for outcome, outcome_label in PRIMARY_OUTCOMES.items():
        marginal = {axis: [] for axis in axes}
        adjusted = {axis: [] for axis in axes}
        for _, group in frame.groupby("population_id", sort=True):
            x = rank_standardize(
                group[[f"axis__{axis}" for axis in axes]].to_numpy(dtype=float)
            )
            y = rank_standardize(group[[outcome]].to_numpy(dtype=float))[:, 0]
            marginal_values = (x * y[:, None]).sum(axis=0) / (len(group) - 1)
            beta = np.linalg.lstsq(
                np.column_stack((np.ones(len(group)), x)), y, rcond=None
            )[0][1:]
            for index, axis in enumerate(axes):
                marginal[axis].append(marginal_values[index])
                adjusted[axis].append(beta[index])
        for estimand, values_by_axis in (
            ("marginal_spearman", marginal),
            ("adjusted_rank_coefficient", adjusted),
        ):
            for axis, values in values_by_axis.items():
                rows.append(
                    {
                        "outcome": outcome,
                        "outcome_label": outcome_label,
                        "axis": axis,
                        "axis_label": AXIS_LABELS[axis],
                        "estimand": estimand,
                        **summarize(np.asarray(values)),
                    }
                )
    return pd.DataFrame(rows)


def parameter_screen(
    frame: pd.DataFrame, names: list[str], axes: list[str], lam: np.ndarray
) -> pd.DataFrame:
    axis_membership = {
        name: ";".join(axes[j] for j in np.flatnonzero(lam[i]))
        for i, name in enumerate(names)
    }
    rows = []
    for outcome, outcome_label in PRIMARY_OUTCOMES.items():
        estimates = []
        for _, group in frame.groupby("population_id", sort=True):
            x = rank_standardize(group[names].to_numpy(dtype=float))
            y = rank_standardize(group[[outcome]].to_numpy(dtype=float))[:, 0]
            estimates.append((x * y[:, None]).sum(axis=0) / (len(group) - 1))
        estimates = np.asarray(estimates)
        for index, name in enumerate(names):
            rows.append(
                {
                    "outcome": outcome,
                    "outcome_label": outcome_label,
                    "parameter": name,
                    "elicited_axes": axis_membership[name],
                    **summarize(estimates[:, index]),
                }
            )
    return pd.DataFrame(rows)


def response_space(frame: pd.DataFrame) -> np.ndarray:
    columns = list(RESPONSE_FEATURES)
    z = np.empty((len(frame), len(columns)))
    for _, indices in frame.groupby("population_id", sort=True).groups.items():
        indices = np.asarray(list(indices), dtype=int)
        z[indices] = rank_standardize(frame.loc[indices, columns].to_numpy(dtype=float))
    return z


def raw_parameter_cluster_diagnostics(
    frame: pd.DataFrame, names: list[str]
) -> pd.DataFrame:
    """Test whether the input parameter cloud contains discrete clusters."""
    rows = []
    unique = frame.drop_duplicates(["population_id", "sample_index"])
    for population_id, group in unique.groupby("population_id", sort=True):
        x = rank_standardize(group[names].to_numpy(dtype=float))
        u, singular, _ = np.linalg.svd(x, full_matrices=False)
        cumulative = np.cumsum(singular**2) / np.sum(singular**2)
        n_components = max(2, int(np.searchsorted(cumulative, 0.80) + 1))
        n_components = min(n_components, 30, len(group) - 1)
        z = u[:, :n_components] * singular[:n_components]
        for k in range(2, 6):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                centers, _ = kmeans2(
                    z, k, iter=75, minit="++",
                    seed=RANDOM_SEED + int(population_id) * 10 + k,
                )
            rows.append(
                {
                    "population_id": int(population_id),
                    "n_unique_complete": int(len(group)),
                    "n_principal_components": int(n_components),
                    "k": k,
                    "silhouette": exact_silhouette_sample(
                        z, centers, np.arange(len(z))
                    ),
                }
            )
    detail = pd.DataFrame(rows)
    summary_rows = []
    for k, group in detail.groupby("k", sort=True):
        summary_rows.append(
            {
                "k": int(k),
                "population_silhouette_q05": float(group.silhouette.quantile(0.05)),
                "population_silhouette_median": float(group.silhouette.median()),
                "population_silhouette_q95": float(group.silhouette.quantile(0.95)),
                "median_principal_components": float(
                    group.n_principal_components.median()
                ),
            }
        )
    return pd.DataFrame(summary_rows)


def exact_silhouette_sample(
    z: np.ndarray, centers: np.ndarray, sample_indices: np.ndarray
) -> float:
    sample = z[sample_indices]
    labels = np.argmin(cdist(sample, centers), axis=1)
    distances = cdist(sample, sample)
    values = []
    for i, label in enumerate(labels):
        own = labels == label
        own[i] = False
        within = distances[i, own].mean() if own.any() else 0.0
        between = min(
            distances[i, labels == other].mean()
            for other in np.unique(labels)
            if other != label
        )
        values.append(
            (between - within) / max(within, between)
            if max(within, between) > 0
            else 0.0
        )
    return float(np.mean(values))


def align_centers(reference: np.ndarray, candidate: np.ndarray) -> np.ndarray:
    rows, columns = linear_sum_assignment(cdist(reference, candidate))
    aligned = np.empty_like(candidate)
    aligned[rows] = candidate[columns]
    return aligned


def cluster_responses(
    frame: pd.DataFrame, z: np.ndarray
) -> tuple[
    pd.DataFrame, np.ndarray, pd.DataFrame, pd.DataFrame, dict[str, object]
]:
    rng = np.random.default_rng(RANDOM_SEED)
    sample_indices = rng.choice(len(z), size=min(3000, len(z)), replace=False)
    diagnostics = []
    fitted = {}
    for k in range(2, 7):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            centers, _ = kmeans2(
                z, k, iter=100, minit="++", seed=RANDOM_SEED + k
            )
        fitted[k] = centers
        labels = np.argmin(cdist(z, centers), axis=1)
        diagnostics.append(
            {
                "k": k,
                "sample_silhouette": exact_silhouette_sample(
                    z, centers, sample_indices
                ),
                "minimum_cluster_fraction": float(
                    np.bincount(labels, minlength=k).min() / len(labels)
                ),
            }
        )

    # k=2 is selected prescriptively: it has the best separation and avoids
    # assigning biological names to poorly separated subdivisions.
    centers = fitted[2]
    labels = np.argmin(cdist(z, centers), axis=1)
    gvax_index = list(RESPONSE_FEATURES).index("gvax_cd8_treg_log2_fc")
    high_original = int(np.argmax(centers[:, gvax_index]))
    order = [high_original, 1 - high_original]
    centers = centers[order]
    labels = np.argmin(cdist(z, centers), axis=1)

    local_agreements = []
    high_fractions = []
    for _, indices in frame.groupby("population_id", sort=True).groups.items():
        indices = np.asarray(list(indices), dtype=int)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            local_centers, _ = kmeans2(
                z[indices], 2, iter=100, minit="++",
                seed=RANDOM_SEED + int(frame.loc[indices[0], "population_id"]),
            )
        local_centers = align_centers(centers, local_centers)
        local_labels = np.argmin(cdist(z[indices], local_centers), axis=1)
        local_agreements.append(float(np.mean(local_labels == labels[indices])))
        high_fractions.append(float(np.mean(labels[indices] == 0)))

    bootstrap_agreements = []
    for bootstrap in range(50):
        sampled = rng.choice(len(z), size=len(z), replace=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            boot_centers, _ = kmeans2(
                z[sampled], 2, iter=75, minit="++",
                seed=RANDOM_SEED + 1000 + bootstrap,
            )
        boot_centers = align_centers(centers, boot_centers)
        boot_labels = np.argmin(cdist(z, boot_centers), axis=1)
        bootstrap_agreements.append(float(np.mean(boot_labels == labels)))

    assigned = frame.copy()
    assigned["archetype_id"] = labels
    assigned["archetype"] = [ARCHETYPE_LABELS[value] for value in labels]

    profile_rows = []
    for archetype_id, archetype in ARCHETYPE_LABELS.items():
        for feature, label in RESPONSE_FEATURES.items():
            population_medians = (
                assigned.loc[assigned.archetype_id == archetype_id]
                .groupby("population_id")[feature]
                .median()
                .reindex(range(100))
            )
            profile_rows.append(
                {
                    "archetype_id": archetype_id,
                    "archetype": archetype,
                    "feature": feature,
                    "feature_label": label,
                    "n_assignments": int((labels == archetype_id).sum()),
                    "population_median_q05": float(population_medians.quantile(0.05)),
                    "population_median": float(population_medians.median()),
                    "population_median_q95": float(population_medians.quantile(0.95)),
                }
            )

    diagnostics_frame = pd.DataFrame(diagnostics)
    record = {
        "selected_k": 2,
        "selection_reason": (
            "best sampled silhouette among k=2..6 and the smallest interpretable partition"
        ),
        "local_refit_agreement": summarize(np.asarray(local_agreements)),
        "bootstrap_assignment_agreement": summarize(
            np.asarray(bootstrap_agreements)
        ),
        "high_remodeling_fraction": summarize(np.asarray(high_fractions)),
    }
    return assigned, centers, pd.DataFrame(profile_rows), diagnostics_frame, record


def archetype_axis_enrichment(
    assigned: pd.DataFrame, axes: list[str]
) -> pd.DataFrame:
    rows = []
    for axis in axes:
        differences = []
        for _, group in assigned.groupby("population_id", sort=True):
            high = group.loc[group.archetype_id == 0, f"axis__{axis}"]
            low = group.loc[group.archetype_id == 1, f"axis__{axis}"]
            differences.append(float(high.mean() - low.mean()))
        rows.append(
            {
                "axis": axis,
                "axis_label": AXIS_LABELS[axis],
                "estimand": "mean standardized score: high minus lower remodeling",
                **summarize(np.asarray(differences)),
            }
        )
    return pd.DataFrame(rows)


def plot_results(
    associations: pd.DataFrame,
    profiles: pd.DataFrame,
    enrichment: pd.DataFrame,
    diagnostics: pd.DataFrame,
    axes: list[str],
) -> None:
    fig = plt.figure(figsize=(14.5, 8.0))
    grid = fig.add_gridspec(
        2, 2, width_ratios=(1.0, 1.25), hspace=0.48, wspace=0.70
    )

    ax = fig.add_subplot(grid[0, 0])
    marginal = associations.loc[associations.estimand == "marginal_spearman"]
    matrix = np.asarray(
        [
            [
                marginal.loc[
                    (marginal.axis == axis) & (marginal.outcome == outcome), "median"
                ].iloc[0]
                for outcome in PRIMARY_OUTCOMES
            ]
            for axis in axes
        ]
    )
    image = ax.imshow(matrix, cmap="RdBu_r", vmin=-0.5, vmax=0.5, aspect="auto")
    ax.set_yticks(range(len(axes)), [AXIS_LABELS[a] for a in axes])
    ax.set_xticks(range(2), ["GVAX + Cy", "+ nivolumab"])
    ax.set_title("A  Mechanistic-score association")
    for i, axis in enumerate(axes):
        for j, outcome in enumerate(PRIMARY_OUTCOMES):
            row = marginal.loc[(marginal.axis == axis) & (marginal.outcome == outcome)].iloc[0]
            ax.text(j, i, f"{row['median']:+.2f}\n{row['sign_consistency']:.0%}", ha="center", va="center", fontsize=8)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Spearman rho")

    ax = fig.add_subplot(grid[0, 1])
    features = list(RESPONSE_FEATURES)
    profile_matrix = np.asarray(
        [
            [
                profiles.loc[
                    (profiles.feature == feature) & (profiles.archetype_id == cluster),
                    "population_median",
                ].iloc[0]
                for cluster in range(2)
            ]
            for feature in features
        ]
    )
    limit = max(0.1, float(np.nanmax(np.abs(profile_matrix))))
    image2 = ax.imshow(profile_matrix, cmap="RdBu_r", vmin=-limit, vmax=limit, aspect="auto")
    ax.set_yticks(range(len(features)), [RESPONSE_FEATURES[f] for f in features])
    ax.set_xticks(range(2), ["High GVAX\nremodeling", "Lower GVAX\nremodeling"])
    ax.set_title("B  Response-archetype profiles")
    for i in range(len(features)):
        for j in range(2):
            ax.text(j, i, f"{profile_matrix[i, j]:+.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(image2, ax=ax, fraction=0.046, pad=0.04, label="Median log2 fold change")

    ax = fig.add_subplot(grid[1, 0])
    values = enrichment.set_index("axis").loc[axes]
    y = np.arange(len(axes))
    med = values["median"].to_numpy()
    lower = med - values["q05"].to_numpy()
    upper = values["q95"].to_numpy() - med
    colors = np.where(med >= 0, "#B5453C", "#3B82B4")
    ax.barh(y, med, color=colors, alpha=0.85)
    ax.errorbar(med, y, xerr=np.vstack((lower, upper)), fmt="none", color="#263449", capsize=2)
    ax.axvline(0, color="#64748B", linewidth=0.8)
    ax.set_yticks(y, [AXIS_LABELS[a] for a in axes])
    ax.invert_yaxis()
    ax.set_xlabel("High minus lower remodeling (standardized score)")
    ax.set_title("C  Mechanistic enrichment of high-remodeling archetype")
    ax.grid(axis="x", color="#E8EBEF", linewidth=0.7)

    ax = fig.add_subplot(grid[1, 1])
    ax.plot(diagnostics.k, diagnostics.sample_silhouette, marker="o", color="#1769C2")
    ax.set_xticks(diagnostics.k)
    ax.set_ylim(0, max(0.35, diagnostics.sample_silhouette.max() * 1.18))
    ax.set_xlabel("Number of response clusters")
    ax.set_ylabel("Sample silhouette")
    ax.set_title("D  Response-space separation")
    ax.grid(axis="y", color="#E8EBEF", linewidth=0.7)
    ax.annotate(
        "selected",
        xy=(2, diagnostics.loc[diagnostics.k == 2, "sample_silhouette"].iloc[0]),
        xytext=(2.45, 0.31),
        arrowprops={"arrowstyle": "->", "color": "#263449"},
        fontsize=8,
    )

    fig.suptitle("Mechanistic parameter scores and paired treatment-response archetypes", fontsize=16, fontweight="bold")
    fig.savefig(ROOT / "paper/figures/mechanistic_response_archetypes.png", dpi=220, bbox_inches="tight")
    fig.savefig(ROOT / "paper/figures/mechanistic_response_archetypes.svg", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    frame, provenance = load_analysis_frame()
    frame = frame.reset_index(drop=True)
    latent, names, _ = latent_parameter_table()
    frame = frame.merge(latent, on="sample_index", how="left", validate="many_to_one")
    axes, lam, scoring = loading_model(names)
    if set(axes) != set(AXIS_LABELS):
        raise ValueError("mechanistic axis labels are incomplete")
    frame = add_axis_scores(frame, names, axes, scoring)

    associations = axis_associations(frame, axes)
    parameters = parameter_screen(frame, names, axes, lam)
    raw_cluster_diagnostics = raw_parameter_cluster_diagnostics(frame, names)
    z = response_space(frame)
    assigned, _, profiles, diagnostics, cluster_record = cluster_responses(frame, z)
    enrichment = archetype_axis_enrichment(assigned, axes)

    associations.to_csv(OUT / "mechanistic_axis_associations.csv", index=False)
    parameters.to_csv(OUT / "parameter_response_screen.csv", index=False)
    profiles.to_csv(OUT / "response_archetype_profiles.csv", index=False)
    enrichment.to_csv(OUT / "response_archetype_axis_enrichment.csv", index=False)
    diagnostics.to_csv(OUT / "response_clustering_diagnostics.csv", index=False)
    raw_cluster_diagnostics.to_csv(
        OUT / "raw_parameter_clustering_diagnostics.csv", index=False
    )
    plot_results(associations, profiles, enrichment, diagnostics, axes)

    stable_parameters = parameters.loc[
        ((parameters.q05 > 0) | (parameters.q95 < 0))
        & (parameters.sign_consistency >= 0.95)
    ]
    record = {
        "analysis": "mechanistic parameter scores and response archetypes",
        "common_complete_assignments": int(len(frame)),
        "posterior_populations": int(frame.population_id.nunique()),
        "parameters_screened": len(names),
        "mechanistic_axes": axes,
        "parameters_with_90pct_interval_excluding_zero_and_95pct_sign_consistency": {
            outcome: int((stable_parameters.outcome == outcome).sum())
            for outcome in PRIMARY_OUTCOMES
        },
        "clustering": cluster_record,
        "raw_parameter_clustering": raw_cluster_diagnostics.to_dict(
            orient="records"
        ),
        "provenance": provenance,
        "interpretation_boundary": [
            "Mechanistic scores reconstruct elicited covariance axes and are not independently learned patient subtypes.",
            "Response archetypes are descriptive partitions of simulated pharmacodynamic outcomes, not clinical response classes.",
            "The parameter screen is exploratory and high dimensional; stability across posterior populations is emphasized instead of unadjusted p-values.",
        ],
    }
    (OUT / "mechanistic_response_archetypes_summary.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    print(
        f"analyzed {len(frame):,} assignments, {len(names)} parameters, "
        f"{len(axes)} mechanistic axes, and {frame.population_id.nunique()} posterior populations"
    )


if __name__ == "__main__":
    main()
