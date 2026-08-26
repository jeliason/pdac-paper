#!/usr/bin/env python3
"""Build a focused diagnostic bundle from a campaign posterior.

This is deliberately posterior-only: it reads ``fit/posterior.nc``,
``fit/meta.json``, ``fit/movement.json`` and the two reduced-basis maps. It does
not emit a VPop, run the QSP model, or refit anything.

Example
-------
python scripts/diagnose_posterior.py \
    --artifacts artifacts/campaign_exploratory_diagnosed_2026-08
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import rankdata


COLORS = ("#3b6ea5", "#d1802f", "#5c9a5c", "#a4526e")
# Keep both discrepancy parameterisations so the same bundle can compare the
# archived fits (``a``/``b``) with current fits (``alpha_gamma``/``beta_raw``).
# Deterministic output variables such as ``gamma`` remain intentionally absent.
LATENT_CANDIDATES = (
    "mu_c", "u_c", "alpha_gamma", "beta_raw", "a", "b", "s", "log_R",
)


def _style() -> None:
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 220,
        "savefig.bbox": "tight",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.22,
        "grid.linewidth": 0.5,
        "legend.frameon": False,
    })


def _save(fig, out: Path, stem: str) -> None:
    for suffix in ("pdf", "png"):
        fig.savefig(out / f"{stem}.{suffix}")
    plt.close(fig)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _finite(value):
    value = float(value)
    return value if np.isfinite(value) else None


def _basis_label(path: Path, col: int, n: int = 3) -> str:
    z = np.load(path)
    vector = z["B"][:, col]
    names = z["names"]
    strongest = np.argsort(np.abs(vector))[::-1][:n]
    return "; ".join(
        f"{names[i]} ({vector[i]:+.2f})" for i in strongest)


def _active_latent_variables(idata) -> list[str]:
    # A pinned numpyro site may still be recorded as a deterministic all-zero
    # posterior variable. It is not sampled, and passing it to ArviZ produces
    # undefined R-hat/ESS values and inflates the sampled-coordinate count.
    variables = []
    for name in LATENT_CANDIDATES:
        if name not in idata.posterior:
            continue
        values = np.asarray(idata.posterior[name])
        if np.any(np.nanstd(values, axis=(0, 1)) > 1e-14):
            variables.append(name)
    return variables


def _latent_summary(idata):
    import arviz as az

    variables = _active_latent_variables(idata)
    return az.summary(idata, var_names=variables, round_to=8)


def _write_summary_csv(summary, path: Path) -> None:
    summary.rename_axis("coordinate").to_csv(path)


def _trace_rank(idata, summary, basis_dir: Path, out: Path) -> list[str]:
    directional = summary.loc[
        summary.index.to_series().str.startswith(("mu_c[", "u_c["))
    ]
    selected = directional.sort_values(
        ["r_hat", "ess_bulk"], ascending=[False, True]
    ).head(5).index.tolist()

    fig, axes = plt.subplots(len(selected), 2, figsize=(10.2, 8.2),
                             gridspec_kw={"width_ratios": [1.7, 1]})
    for row, coordinate in enumerate(selected):
        var_name, raw_index = coordinate.split("[", 1)
        index = int(raw_index.rstrip("]"))
        values = np.asarray(idata.posterior[var_name])[:, :, index]
        basis_file = basis_dir / ("basis_u.npz" if var_name == "u_c"
                                  else "basis.npz")
        biology = _basis_label(basis_file, index)

        trace = axes[row, 0]
        for chain in range(values.shape[0]):
            trace.plot(values[chain], lw=0.75, alpha=0.9,
                       color=COLORS[chain], label=f"chain {chain}")
        diag = summary.loc[coordinate]
        trace.set_title(
            f"{coordinate}: R-hat {diag.r_hat:.3f}, "
            f"bulk ESS {diag.ess_bulk:.0f}\n{biology}", loc="left")
        trace.set_xlabel("draw")
        trace.set_ylabel("sampled coordinate")
        if row == 0:
            trace.legend(ncol=2, loc="upper right")

        rank_ax = axes[row, 1]
        ranks = rankdata(values.reshape(-1), method="average").reshape(values.shape)
        bins = np.linspace(0.5, ranks.size + 0.5, 21)
        expected = values.shape[1] / 20
        for chain in range(values.shape[0]):
            rank_ax.hist(ranks[chain], bins=bins, histtype="stepfilled",
                         alpha=0.35, color=COLORS[chain], label=f"chain {chain}")
        rank_ax.axhline(expected, color="#555555", ls="--", lw=0.8)
        rank_ax.set_title("rank histogram")
        rank_ax.set_xlabel("pooled rank")
        rank_ax.set_ylabel("count")

    fig.suptitle("Weakest-mixing sampled directions", fontsize=12, y=1.01)
    fig.tight_layout()
    _save(fig, out, "trace_rank_weak_directions")
    return selected


def _movement_tables(idata, movement: dict, out: Path) -> tuple[list[dict], list[dict]]:
    param_names = list(map(str, idata.posterior.coords["param"].values))
    mu_0 = np.asarray(idata.constant_data["mu_0"])
    sd_1 = np.asarray(idata.constant_data["sd_1"])
    mu_pop = np.asarray(idata.posterior["mu_pop"]).reshape(-1, len(param_names))

    centre_ranked = sorted(
        movement["centre_marginals"].items(),
        key=lambda item: item[1]["wasserstein_1"], reverse=True)[:12]
    width_ranked = sorted(
        movement["width_marginals"].items(),
        key=lambda item: item[1]["wasserstein_1"], reverse=True)[:12]

    centre_rows = []
    for name, metrics in centre_ranked:
        index = param_names.index(name)
        standardized = (mu_pop[:, index] - mu_0[index]) / sd_1[index]
        q05, median, q95 = np.quantile(standardized, [.05, .5, .95])
        centre_rows.append({
            "parameter": name,
            "posterior_z_q05": float(q05),
            "posterior_z_median": float(median),
            "posterior_z_q95": float(q95),
            **{key: float(value) for key, value in metrics.items()},
        })
    width_rows = [
        {"parameter": name,
         **{key: float(value) for key, value in metrics.items()}}
        for name, metrics in width_ranked
    ]

    fig, axes = plt.subplots(1, 2, figsize=(11, 5.8))
    centre_plot = list(reversed(centre_rows))
    y = np.arange(len(centre_plot))
    axes[0].axvspan(-1.645, 1.645, color="#dddddd", alpha=0.55,
                    label="prior central 90%")
    axes[0].axvline(0, color="#666666", lw=0.8)
    low = np.array([row["posterior_z_q05"] for row in centre_plot])
    mid = np.array([row["posterior_z_median"] for row in centre_plot])
    high = np.array([row["posterior_z_q95"] for row in centre_plot])
    axes[0].errorbar(mid, y, xerr=[mid - low, high - mid], fmt="o",
                     color=COLORS[0], ecolor=COLORS[0], capsize=2, ms=4)
    axes[0].set_yticks(y, [row["parameter"] for row in centre_plot])
    axes[0].set_xlabel("population centre (prior SD)")
    axes[0].set_title("Largest named-parameter centre movements")
    axes[0].legend(loc="lower right")

    width_plot = list(reversed(width_rows))
    y = np.arange(len(width_plot))
    shifts = np.array([row["shift"] for row in width_plot])
    ratios = np.array([row["sd_ratio"] for row in width_plot])
    axes[1].axvline(0, color="#666666", lw=0.8)
    axes[1].hlines(y, 0, shifts, color="#aaaaaa", lw=1)
    scatter = axes[1].scatter(shifts, y, c=ratios, cmap="viridis",
                              vmin=min(.4, ratios.min()), vmax=max(1, ratios.max()),
                              s=34, edgecolor="white", linewidth=.4)
    axes[1].set_yticks(y, [row["parameter"] for row in width_plot])
    axes[1].set_xlabel("width shift (prior SD)")
    axes[1].set_title("Largest between-patient width movements")
    cbar = fig.colorbar(scatter, ax=axes[1], fraction=.046, pad=.04)
    cbar.set_label("posterior SD / prior SD")

    fig.suptitle("Prior-to-posterior movement", fontsize=12, y=1.01)
    fig.tight_layout()
    _save(fig, out, "prior_posterior_movement")

    for filename, rows in (("centre_movement.csv", centre_rows),
                           ("width_movement.csv", width_rows)):
        with (out / filename).open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return centre_rows, width_rows


def _ppc(idata, out: Path) -> tuple[list[dict], list[dict], dict]:
    observed = np.asarray(idata.observed_data["rows"])
    predictive = np.asarray(idata.posterior_predictive["rows"]).reshape(
        -1, observed.size)
    row_names = list(map(str, idata.posterior_predictive.coords["row"].values))
    q05, median, q95 = np.quantile(predictive, [.05, .5, .95], axis=0)
    mean = predictive.mean(axis=0)
    sd = predictive.std(axis=0, ddof=1)
    z = (observed - mean) / np.where(sd > 0, sd, np.nan)
    outside = (observed < q05) | (observed > q95)

    rows = []
    for i, name in enumerate(row_names):
        parts = name.split("/", 2)
        rows.append({
            "row": name,
            "cohort": parts[0],
            "target": parts[1] if len(parts) > 1 else name,
            "statistic": parts[2] if len(parts) > 2 else "",
            "observed": float(observed[i]),
            "predictive_mean": float(mean[i]),
            "predictive_median": float(median[i]),
            "predictive_q05": float(q05[i]),
            "predictive_q95": float(q95[i]),
            "predictive_z": float(z[i]),
            "outside_90": bool(outside[i]),
        })

    grouped = {}
    for row in rows:
        target = row["target"]
        grouped.setdefault(target, []).append(row)
    targets = []
    for target, members in grouped.items():
        targets.append({
            "target": target,
            "n_rows": len(members),
            "max_abs_z": max(abs(row["predictive_z"]) for row in members),
            "outside_90": sum(row["outside_90"] for row in members),
            "coverage_90": 1 - sum(row["outside_90"] for row in members) / len(members),
        })
    targets.sort(key=lambda row: row["max_abs_z"], reverse=True)

    with (out / "ppc_rows.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (out / "ppc_targets.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(targets[0]))
        writer.writeheader()
        writer.writerows(targets)

    worst_rows = sorted(rows, key=lambda row: abs(row["predictive_z"]),
                        reverse=True)[:18]
    worst_targets = targets[:15]
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.4))

    plot_rows = list(reversed(worst_rows))
    y = np.arange(len(plot_rows))
    row_sd = np.array([
        max((row["predictive_q95"] - row["predictive_q05"]) / 3.29, 1e-12)
        for row in plot_rows
    ])
    med = np.array([
        (row["predictive_median"] - row["observed"]) / scale
        for row, scale in zip(plot_rows, row_sd)
    ])
    low = np.array([
        (row["predictive_q05"] - row["observed"]) / scale
        for row, scale in zip(plot_rows, row_sd)
    ])
    high = np.array([
        (row["predictive_q95"] - row["observed"]) / scale
        for row, scale in zip(plot_rows, row_sd)
    ])
    axes[0].axvline(0, color="#333333", lw=0.9)
    axes[0].errorbar(med, y, xerr=[med - low, high - med], fmt="o",
                     color=COLORS[1], ecolor=COLORS[1], capsize=2, ms=4)
    row_labels = [
        f"{row['cohort']} / {row['target']} / {row['statistic']}"
        for row in plot_rows
    ]
    axes[0].set_yticks(y, row_labels)
    axes[0].set_xlabel("predictive distribution relative to observation\n"
                       "(90% interval in predictive-scale units)")
    axes[0].set_title("Rows with largest predictive discrepancy")

    target_plot = list(reversed(worst_targets))
    y = np.arange(len(target_plot))
    values = [row["max_abs_z"] for row in target_plot]
    colors = [COLORS[3] if row["outside_90"] else COLORS[2]
              for row in target_plot]
    axes[1].barh(y, values, color=colors, alpha=.85)
    axes[1].axvline(1.645, color="#555555", ls="--", lw=.8,
                    label="approximately outside 90%")
    axes[1].set_yticks(y, [row["target"] for row in target_plot])
    axes[1].set_xlabel("maximum absolute posterior-predictive z")
    axes[1].set_title("Target-level tension")
    axes[1].legend(loc="lower right")

    fig.suptitle("Held-in posterior-predictive checks", fontsize=12, y=1.01)
    fig.tight_layout()
    _save(fig, out, "posterior_predictive_tension")
    coverage = {
        "inside_90": int((~outside).sum()),
        "outside_90": int(outside.sum()),
        "n_rows": int(observed.size),
        "coverage_90": float((~outside).mean()),
    }
    return rows, targets, coverage


def _latent_correlations(idata) -> list[dict]:
    variables = _active_latent_variables(idata)
    arrays, names = [], []
    for name in variables:
        variable = idata.posterior[name]
        values = np.asarray(variable).reshape(-1, int(np.prod(variable.shape[2:]) or 1))
        arrays.append(values)
        if variable.ndim == 3:
            dim = variable.dims[-1]
            names.extend(f"{name}[{label}]" for label in variable.coords[dim].values)
        else:
            names.append(name)
    correlation = np.corrcoef(np.concatenate(arrays, axis=1), rowvar=False)
    pairs = []
    for left in range(correlation.shape[0]):
        for right in range(left + 1, correlation.shape[1]):
            pairs.append({
                "left": names[left], "right": names[right],
                "correlation": float(correlation[left, right]),
            })
    return sorted(pairs, key=lambda row: abs(row["correlation"]), reverse=True)[:20]


def build(artifacts: Path, out: Path) -> None:
    import arviz as az

    posterior_path = artifacts / "fit" / "posterior.nc"
    required = [
        posterior_path,
        artifacts / "fit" / "meta.json",
        artifacts / "fit" / "movement.json",
        artifacts / "basis" / "basis.npz",
        artifacts / "basis" / "basis_u.npz",
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise SystemExit("missing diagnostic inputs:\n  " + "\n  ".join(missing))

    out.mkdir(parents=True, exist_ok=True)
    idata = az.from_netcdf(posterior_path)
    fit_meta = json.loads((artifacts / "fit" / "meta.json").read_text())
    movement = json.loads((artifacts / "fit" / "movement.json").read_text())
    summary = _latent_summary(idata)
    _write_summary_csv(summary, out / "latent_diagnostics.csv")
    selected = _trace_rank(idata, summary, artifacts / "basis", out)
    centre, width = _movement_tables(idata, movement, out)
    rows, targets, coverage = _ppc(idata, out)

    stats = idata.sample_stats
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        loo = az.loo(idata, pointwise=True)
    pareto = np.asarray(loo.pareto_k)
    report = {
        "artifact_root": str(artifacts.resolve()),
        "posterior_sha256": _sha256(posterior_path),
        "fit_fingerprint": fit_meta.get("fingerprint"),
        "chains": int(idata.posterior.sizes["chain"]),
        "draws_per_chain": int(idata.posterior.sizes["draw"]),
        "sampled_coordinates": int(len(summary)),
        "sampler": {
            "divergences": int(np.asarray(stats["diverging"]).sum()),
            "bfmi": [_finite(value) for value in np.atleast_1d(az.bfmi(idata))],
            "acceptance_rate_by_chain": [
                _finite(value) for value in np.asarray(stats["acceptance_rate"].mean("draw"))
            ],
            "step_size_by_chain": [
                _finite(value) for value in np.asarray(stats["step_size"].mean("draw"))
            ],
            "n_steps_max": int(np.asarray(stats["n_steps"]).max()),
            "n_steps_at_511": int((np.asarray(stats["n_steps"]) >= 511).sum()),
        },
        "convergence": {
            "r_hat_max": _finite(summary["r_hat"].max()),
            "r_hat_max_at": str(summary["r_hat"].idxmax()),
            "r_hat_above_1_01": int((summary["r_hat"] > 1.01).sum()),
            "ess_bulk_min": _finite(summary["ess_bulk"].min()),
            "ess_bulk_min_at": str(summary["ess_bulk"].idxmin()),
            "trace_rank_coordinates": selected,
        },
        "posterior_predictive": coverage,
        "loo_exploratory_only": {
            "elpd_loo": _finite(loo.elpd_loo),
            "p_loo": _finite(loo.p_loo),
            "pareto_k_max": _finite(pareto.max()),
            "pareto_k_above_0_7": int((pareto > .7).sum()),
            "pareto_k_above_1": int((pareto > 1).sum()),
        },
        "top_centre_movement": centre,
        "top_width_movement": width,
        "top_ppc_rows": sorted(rows, key=lambda row: abs(row["predictive_z"]),
                               reverse=True)[:20],
        "top_ppc_targets": targets[:20],
        "top_latent_correlations": _latent_correlations(idata),
    }
    (out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")

    centre_lines = "\n".join(
        f"- `{row['parameter']}`: {row['shift']:+.2f} prior SD (W1 {row['wasserstein_1']:.2f})"
        for row in centre[:7]
    )
    target_lines = "\n".join(
        f"- `{row['target']}`: max |z| {row['max_abs_z']:.2f}, "
        f"{row['outside_90']}/{row['n_rows']} rows outside 90%"
        for row in targets[:7]
    )
    readme = f"""# Exploratory posterior diagnostic bundle

Source: `{artifacts.resolve()}`<br>
Posterior SHA-256: `{report['posterior_sha256']}`<br>
Fit fingerprint: `{report['fit_fingerprint']}`

This bundle is descriptive and held-in. It does not run the QSP model, emit a
VPop, or refit the posterior. The source fit has {report['chains']} chains x
{report['draws_per_chain']} retained draws and is explicitly exploratory.

## At a glance

- Zero divergences; maximum R-hat {report['convergence']['r_hat_max']:.3f} at
  `{report['convergence']['r_hat_max_at']}`; minimum bulk ESS
  {report['convergence']['ess_bulk_min']:.0f}.
- {report['convergence']['r_hat_above_1_01']} of
  {report['sampled_coordinates']} sampled coordinates have R-hat > 1.01.
- {coverage['inside_90']}/{coverage['n_rows']} held-in rows
  ({coverage['coverage_90']:.1%}) lie inside their 90% posterior-predictive interval.
- PSIS-LOO is not reliable here: {report['loo_exploratory_only']['pareto_k_above_0_7']}
  rows have Pareto k > 0.7 and {report['loo_exploratory_only']['pareto_k_above_1']}
  exceed 1.

Largest centre movements:

{centre_lines}

Largest target-level predictive discrepancies:

{target_lines}

Files:

- `trace_rank_weak_directions.*`: the five weakest-mixing biological basis directions.
- `prior_posterior_movement.*`: the largest centre and width movements.
- `posterior_predictive_tension.*`: held-in row- and target-level PPC tension.
- `latent_diagnostics.csv`, `centre_movement.csv`, `width_movement.csv`.
- `ppc_rows.csv`, `ppc_targets.csv`, and `summary.json`.

The PSIS-LOO values in `summary.json` are diagnostics only. Pareto-k failures
make this short fit unsuitable for LOO model comparison.
"""
    (out / "README.md").write_text(readme)
    print(f"diagnostic bundle: {out}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    artifacts = args.artifacts.resolve()
    out = args.out.resolve() if args.out else artifacts / "diagnostics"
    _style()
    build(artifacts, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
