"""Diagnose composition and niche explanations for the baseline Tpex signal.

The population-wide checks reuse the released paired simulations. Absolute
cell counts and niche occupancy are available only for the existing 60-patient
longitudinal subset. These are observational diagnostics, not interventions.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from campaign.generated import observables  # noqa: E402
from paper.analysis.baseline_response_analysis import (  # noqa: E402
    load_analysis_frame,
    sha256,
    summarize,
)

OUT = Path(__file__).resolve().parent
TRAJECTORIES = ROOT / "tmp/longitudinal_biomarker_data"


def rank_correlation(x, y, controls=()) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    columns = [x, y] + [np.asarray(c, dtype=float) for c in controls]
    valid = np.all(np.isfinite(np.column_stack(columns)), axis=1)
    ranked = np.column_stack([rankdata(c[valid]) for c in columns])
    if len(ranked) < 10 or np.any(np.std(ranked[:, :2], axis=0) == 0):
        raise ValueError("correlation requires at least ten varying observations")
    residuals = ranked[:, :2]
    if controls:
        design = np.column_stack([np.ones(len(ranked)), ranked[:, 2:]])
        if np.linalg.matrix_rank(design) != design.shape[1]:
            raise ValueError("partial rank controls are linearly dependent")
        residuals = residuals - design @ np.linalg.lstsq(design, residuals, rcond=None)[0]
        if np.any(np.std(residuals, axis=0) < 1e-10 * np.std(ranked[:, :2], axis=0)):
            raise ValueError("controls completely explain a ranked variable")
    return float(np.corrcoef(residuals.T)[0, 1])


def population_checks():
    frame, provenance = load_analysis_frame()
    path = ROOT / "artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet"
    extra = pd.read_parquet(
        path,
        columns=["sample_index", "cd8_fraction@0", "treg_fraction@0"],
    ).rename(columns={"cd8_fraction@0": "baseline_cd8", "treg_fraction@0": "baseline_treg"})
    frame = frame.merge(extra, on="sample_index", validate="many_to_one")
    assert np.all(frame[["baseline_cd8", "baseline_treg"]].to_numpy() > 0)
    frame["baseline_pex_nucleated_fraction"] = (
        frame.baseline_cd8 * frame.baseline__progenitor_exhausted_fraction_of_cd8
    )
    frame["baseline_functional_nucleated_fraction"] = frame.baseline_cd8 * (
        1 - frame.baseline__progenitor_exhausted_fraction_of_cd8
        - frame.baseline__terminally_exhausted_fraction_of_cd8
    )
    frame["gvax_cd8_fraction_difference"] = frame.cd8_fraction__gvax - frame.cd8_fraction__untreated
    rows = []
    for population_id, group in frame.groupby("population_id", sort=True):
        for deduplicate in (False, True):
            g = group.drop_duplicates("sample_index") if deduplicate else group
            x = g.baseline__progenitor_exhausted_fraction_of_cd8
            response = g.gvax_cd8_treg_log2_fc
            checks = {
                "pex_fraction_vs_balance_change": (x, response, ()),
                "pex_fraction_vs_balance_change_adjust_cd8": (x, response, (g.baseline_cd8,)),
                "pex_fraction_vs_balance_change_adjust_cd8_treg": (
                    x, response, (g.baseline_cd8, g.baseline_treg)
                ),
                "pex_nucleated_fraction_vs_balance_change": (
                    g.baseline_pex_nucleated_fraction, response, ()
                ),
                "functional_nucleated_fraction_vs_balance_change": (
                    g.baseline_functional_nucleated_fraction, response, ()
                ),
                "pex_fraction_vs_cd8_fraction_difference": (x, g.gvax_cd8_fraction_difference, ()),
                "pex_fraction_vs_cd8_log2_ratio": (x, g.gvax_cd8_log2_fc, ()),
                "pex_fraction_vs_day21_untreated_cd8_fraction": (x, g.cd8_fraction__untreated, ()),
                "pex_fraction_vs_day21_gvax_cd8_fraction": (x, g.cd8_fraction__gvax, ()),
                "pex_fraction_vs_baseline_cd8_fraction": (x, g.baseline_cd8, ()),
            }
            for check, (a, b, controls) in checks.items():
                rows.append({
                    "population_id": int(population_id), "deduplicated": deduplicate,
                    "n": len(g), "check": check,
                    "rho": rank_correlation(a, b, controls),
                })
    estimates = pd.DataFrame(rows)
    summary = [
        {"check": check, "deduplicated": bool(dedup), **summarize(g.rho)}
        for (check, dedup), g in estimates.groupby(["check", "deduplicated"], sort=True)
    ]
    return estimates, summary, provenance


def subset_checks():
    selected_path = OUT / "longitudinal_biomarker_selection.json"
    selection = json.loads(selected_path.read_text())
    sources = {"selection": sha256(selected_path)}
    rows = []
    for arm in ("untreated", "cy_only", "gvax"):
        path = TRAJECTORIES / f"{arm}.parquet"
        sources[arm] = sha256(path)
        table = pd.read_parquet(path).sort_values("sample_index")
        if set(table.sample_index) != set(selection["sample_indices"]):
            raise ValueError("trajectory samples differ from the existing selection")
        if not np.all(table.status == 0):
            raise ValueError("trajectory subset contains failed simulations")
        for _, row in table.iterrows():
            time = np.asarray(row.time, dtype=float)
            if time[0] > 0 or time[-1] < 21 or np.any(np.diff(time) < 0):
                raise ValueError("trajectory does not span days 0--21 monotonically")
            constants = {key: row.get(f"param:{key}", value) for key, value in observables.CONSTANTS.items()}
            species = observables.observables(
                {name: np.asarray(row[name], dtype=float) for name in observables.STATES}, constants
            )
            at = lambda values, day: float(np.interp(day, time, np.asarray(values, dtype=float)))
            baseline_e = at(row["V_T.CD8"], 0)
            baseline_p = at(row["V_T.CD8_pex"], 0)
            baseline_v = at(species["V_T"], 0)
            baseline_cd8 = at(species["CD8_total_T"], 0)
            pex_capacity = row["param:rho_pex_max"] * baseline_v + 1
            renewal_scale = row["param:rho_CD8_max"] * baseline_v + 1
            rows.append({
                "sample_index": int(row.sample_index), "arm": arm,
                "baseline_pex_fraction": baseline_p / baseline_cd8,
                "baseline_pex_count": baseline_p,
                "baseline_total_cd8_count": baseline_cd8,
                "baseline_functional_cd8_count": baseline_e,
                "baseline_pex_niche_occupancy": baseline_p / pex_capacity,
                "baseline_pex_niche_available": 1 - baseline_p / pex_capacity,
                "baseline_cd8_renewal_gate": 1 / (1 + baseline_e / renewal_scale),
                "day21_total_cd8_count": at(species["CD8_total_T"], 21),
                "day21_functional_cd8_count": at(row["V_T.CD8"], 21),
                "day21_treg_count": at(row["V_T.Treg"], 21),
            })
    data = pd.DataFrame(rows)
    baseline = data[data.arm == "untreated"].set_index("sample_index").copy()
    for arm in ("cy_only", "gvax"):
        other = data[data.arm == arm].set_index("sample_index").loc[baseline.index]
        if not np.allclose(other.baseline_pex_fraction, baseline.baseline_pex_fraction, rtol=1e-6):
            raise ValueError("paired arms do not share baseline phenotypes")
        for endpoint in ("total_cd8_count", "functional_cd8_count", "treg_count"):
            baseline[f"{arm}_{endpoint}_difference"] = other[f"day21_{endpoint}"] - baseline[f"day21_{endpoint}"]
        balance = other.day21_total_cd8_count / other.day21_treg_count
        untreated_balance = baseline.day21_total_cd8_count / baseline.day21_treg_count
        baseline[f"{arm}_balance_change"] = np.log2(balance / untreated_balance)
    baseline["gvax_increment_balance_change"] = baseline.gvax_balance_change - baseline.cy_only_balance_change
    reduced = pd.read_parquet(
        ROOT / "artifacts/exact_treatment_reduced/exact_baseline_no_treatment.parquet"
    ).set_index("sample_index")
    expected = reduced.loc[baseline.index, "progenitor_exhausted_fraction_of_cd8@0"]
    relative_error = np.max(np.abs(baseline.baseline_pex_fraction - expected) / np.maximum(np.abs(expected), 1e-12))
    if relative_error > 1e-3:
        raise ValueError("local baseline Tpex fractions disagree with released endpoints")
    records = []
    x = baseline.baseline_pex_fraction
    for column in baseline:
        if column not in {"baseline_pex_fraction", "arm"}:
            records.append({"check": f"pex_fraction_vs_{column}", "rho": rank_correlation(x, baseline[column])})
    for predictor in ("baseline_pex_count", "baseline_functional_cd8_count", "baseline_pex_niche_available", "baseline_cd8_renewal_gate"):
        records.append({"check": f"{predictor}_vs_gvax_balance_change", "rho": rank_correlation(baseline[predictor], baseline.gvax_balance_change)})
    return baseline.reset_index(), {
        "population_id": selection["population_id"], "n_unique_patients": len(baseline),
        "source_sha256": sources, "maximum_relative_baseline_pex_error": float(relative_error),
        "associations": records,
        "occupancy_quantiles": dict(zip(["q10", "median", "q90"], np.quantile(baseline.baseline_pex_niche_occupancy, [.1,.5,.9]).tolist())),
    }


def main():
    estimates, population_summary, provenance = population_checks()
    subset, subset_summary = subset_checks()
    estimates.to_csv(OUT / "baseline_pex_mechanism_population_checks.csv", index=False)
    subset.to_csv(OUT / "baseline_pex_mechanism_subset.csv", index=False)
    report = {
        "analysis": "observational decomposition of baseline progenitor-exhausted CD8 association",
        "provenance": {**provenance, "analysis_script_sha256": sha256(Path(__file__))},
        "population_checks": population_summary,
        "longitudinal_subset": subset_summary,
        "interpretation": "Partial rank associations and existing trajectories generate mechanistic hypotheses. Parameter interventions are required to establish which processes drive the association.",
    }
    (OUT / "baseline_pex_mechanism_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    plot_diagnostics(population_summary)
    for row in population_summary:
        if not row["deduplicated"]:
            print(f"{row['check']}: {row['median']:+.3f} ({row['q05']:+.3f}, {row['q95']:+.3f})")
    print(json.dumps(subset_summary, indent=2))


def plot_diagnostics(population_summary):
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    blue, charcoal = "#2166C1", "#263238"
    figure, axes = plt.subplots(1, 2, figsize=(11.5, 4.2), constrained_layout=True)
    summaries = {r["check"]: r for r in population_summary if not r["deduplicated"]}
    for ax, keys, labels, title in [
        (axes[0], ["pex_fraction_vs_balance_change", "pex_fraction_vs_balance_change_adjust_cd8", "pex_fraction_vs_balance_change_adjust_cd8_treg"],
         ["Unadjusted", "Adjusted for\nbaseline CD8", "Adjusted for\nbaseline CD8 and Treg"], "A  Baseline abundance adjustment"),
        (axes[1], ["pex_fraction_vs_cd8_log2_ratio", "pex_fraction_vs_cd8_fraction_difference"],
         ["CD8 fraction\nlog2(GVAX + Cy / untreated)", "CD8 fraction\nGVAX + Cy minus untreated"], "B  Relative and absolute changes"),
    ]:
        for y, key in enumerate(keys):
            row = summaries[key]
            ax.errorbar(row["median"], y, xerr=[[row["median"] - row["q05"]], [row["q95"] - row["median"]]], fmt="o", color=blue, capsize=3)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels) - 0.5, -0.5)
        ax.axvline(0, color=charcoal, linewidth=0.7, linestyle="--")
        ax.set_xlim(-1, 1)
        ax.set_xlabel("Rank association within populations\nMedian and 90% range across 100 populations")
        ax.set_title(title, loc="left", fontsize=12)
    figure.savefig(OUT / "baseline_pex_mechanism_diagnostics.png", dpi=180)
    plt.close(figure)


if __name__ == "__main__":
    main()
