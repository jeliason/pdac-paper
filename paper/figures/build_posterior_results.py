#!/usr/bin/env python3
"""Build manuscript figures from the four-chain PDAC population posterior.

The posterior archives and their exact reconstruction artifacts are local,
ignored inputs under ``artifacts/``.  The population reconstruction algorithm
is imported from the ``bayes-vpop-paper`` checkout so that this application paper
does not fork the inference implementation.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[2] / "tmp" / "matplotlib"),
)
os.environ.setdefault(
    "XDG_CACHE_HOME",
    str(Path(__file__).resolve().parents[2] / "tmp" / "cache"),
)
os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
import numpy as np

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import PercentFormatter  # noqa: E402


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.check_posterior_status import require_ready  # noqa: E402
from paper.figures.parameter_notation import tex_equation_symbol  # noqa: E402


PAPER = ROOT / "paper"
LOCAL_ARTIFACTS = ROOT / "artifacts"
FIT_TAG = "eligibility_weighted_de_4k100k_from_saved"
CHAIN_COUNT = 4
SUPPORT_ARTIFACTS = (
    "prior.npz",
    "reduction_basis.npz",
    "reduced_random_numbers.npz",
    "emulator_shared.npz",
    "emulator_diagnosis_screen.npz",
)
CALIBRATION_TABLE = "calibration_targets.csv"
OUTPUT_DIAGNOSTICS = f"posterior_{FIT_TAG}_output_diagnostics.json"

SCENARIOS = (
    ("baseline_no_treatment", "Diagnosis"),
    ("clinical_progression", "Progression"),
    ("gvax_neoadjuvant", "GVAX + Cy"),
    ("gvax_nivo_neoadjuvant", "+ nivolumab"),
)

BLUE = "#1769C2"
ORANGE = "#E67E22"
RED = "#C43C39"
GREEN = "#16856B"
GRAY = "#6E7781"
LIGHT_BLUE = "#DCEBFA"

BASELINE_FEATURES = (
    {"label": "CD8/Treg balance", "index": 8, "scale": "log"},
    {"label": "Terminally exhausted CD8", "index": 6, "percent": True},
    {"label": "Progenitor-exhausted CD8", "index": 7, "percent": True},
    {"label": "M1/M2 ratio", "index": 14, "scale": "log"},
    {"label": "Mature cDC fraction", "index": 1, "percent": True},
    {"label": "Collagen volume fraction", "index": 12, "percent": True},
    {"label": "iCAF fraction of CAFs", "index": 13, "percent": True},
    {"label": "Diameter growth (cm/year)", "index": 24},
)

TREATMENT_ENDPOINTS = (
    {"label": "Tumor CD8 fraction", "gvax": 26, "nivo": 32},
    {"label": "Tumor Treg fraction", "gvax": 30, "nivo": 37},
    {"label": "Exhausted CD8 fraction", "gvax": 27, "nivo": 33},
)

PARAMETER_LABELS = {
    "n_pore": "Pore-size exclusion steepness",
    "rho_pex_max": "Progenitor-exhausted CD8 niche",
    "k_CD8_exh_death": "Terminally exhausted CD8 loss",
    "N_IL2_CD4": "IL-2-driven CD4 divisions",
    "Ve_T": "Tumor extracellular volume fraction",
    "k_pex_diff": "Progenitor-to-terminal exhaustion",
    "k_C1_growth": "Tumor-cell growth",
    "cDC1_recruit_target_T": "Tumor cDC1 recruitment set point",
    "k_CD8_T_pro": "Tumor-local CD8 proliferation",
    "rho_Treg_max": "Tumor Treg niche capacity",
    "k_cell_clear": "Generic cellular clearance",
    "cDC2_recruit_target_T": "Tumor cDC2 recruitment set point",
    "q_nCD8_P_out": "Naive-CD8 peripheral egress",
    "q_nCD8_LN_in": "Naive-CD8 lymph-node entry",
    "k_IL6_sec_iCAF": "iCAF IL-6 secretion",
    "rho_CD8_max": "Tumor CD8 niche capacity",
    "k_Mac_rec": "Macrophage recruitment",
    "k_M2_pol": "M2 polarization",
    "k_M1_pol": "M1 polarization",
    "k_CD8_T_vac_pro": "Vaccine-dependent CD8 proliferation",
    "k_CD8_basal_exh": "Basal CD8 exhaustion",
    "k_vas_deg": "Vascular degradation",
    "k_IL10_sec_MDSC": "MDSC IL-10 secretion",
    "k_IFNg_Tsec": "T-cell IFN-gamma secretion",
    "k_IL10_deg": "IL-10 degradation",
    "k_nCD8_death": "Naive-CD8 loss",
    "k_IL2_cons": "IL-2 consumption",
    "y_Ag_per_cell": "Antigen yield per tumor cell",
    "k_IL1_sec": "Tumor IL-1 secretion",
    "V_niche": "Local cytokine-niche volume",
    "q_Treg_P_in": "Treg tumor trafficking",
    "k_stiff_CD8_exh": "Stiffness-driven CD8 exhaustion",
    "k_apCAF_death": "apCAF loss",
}

POPULATION_QUANTILES = np.asarray((0.10, 0.50, 0.90))
POSTERIOR_INTERVAL = np.asarray((0.05, 0.50, 0.95))
EXTERNAL_QUANTILES = np.asarray((0.25, 0.50, 0.75))


def default_bayes_vpop_paper() -> Path:
    """Find the split analysis project, including the transitional workspace."""
    if os.environ.get("BAYES_VPOP_PAPER_ROOT"):
        return Path(os.environ["BAYES_VPOP_PAPER_ROOT"]).expanduser()
    sibling = ROOT.parent / "bayes-vpop-paper"
    return sibling


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bayes-vpop-paper-root",
        dest="bayes_vpop_paper_root",
        type=Path,
        default=default_bayes_vpop_paper(),
        help="checkout providing tools/pdac_numpy.py",
    )
    parser.add_argument("--draws-per-chain", type=int, default=25)
    parser.add_argument("--predictive-draws", type=int, default=100)
    parser.add_argument("--output-dir", type=Path, default=PAPER / "figures")
    parser.add_argument("--summary", type=Path, default=PAPER / "numbers.json")
    parser.add_argument(
        "--learning-csv",
        type=Path,
        default=PAPER / "tables" / "posterior_parameter_learning.csv",
    )
    parser.add_argument(
        "--learning-table",
        type=Path,
        default=PAPER / "tables" / "posterior_parameter_learning.tex",
    )
    parser.add_argument(
        "--external-table",
        type=Path,
        default=PAPER / "tables" / "external_sivakumar.csv",
    )
    parser.add_argument(
        "--external-tex",
        type=Path,
        default=PAPER / "tables" / "external_sivakumar.tex",
    )
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def require_inputs(bayes_vpop_paper_root: Path) -> dict[str, str]:
    required = list(SUPPORT_ARTIFACTS) + [CALIBRATION_TABLE]
    required += [
        f"posterior_{FIT_TAG}_chain{chain}.npz"
        for chain in range(CHAIN_COUNT)
    ]
    required += [
        f"posterior_{FIT_TAG.replace('_slim', '')}_summary.json",
        OUTPUT_DIAGNOSTICS,
    ]

    missing = [name for name in required if not (LOCAL_ARTIFACTS / name).exists()]
    if missing:
        joined = "\n  - ".join(missing)
        raise FileNotFoundError(f"missing local analysis inputs:\n  - {joined}")

    for name in SUPPORT_ARTIFACTS:
        source = bayes_vpop_paper_root / "artifacts" / name
        local = LOCAL_ARTIFACTS / name
        if not source.exists():
            raise FileNotFoundError(source)
        if sha256(source) != sha256(local):
            raise ValueError(f"local {name} does not match the Bayes-VPop reconstruction input")

    source_table = bayes_vpop_paper_root / "data" / CALIBRATION_TABLE
    local_table = LOCAL_ARTIFACTS / CALIBRATION_TABLE
    if sha256(source_table) != sha256(local_table):
        raise ValueError("local calibration table does not match the fitted Bayes-VPop table")

    return {name: sha256(LOCAL_ARTIFACTS / name) for name in required}


def import_bayes_vpop_paper(bayes_vpop_paper_root: Path):
    sys.path.insert(0, str(bayes_vpop_paper_root.resolve()))
    from calibration_data import load_calibration_data  # noqa: PLC0415
    from tools import pdac_numpy as post  # noqa: PLC0415

    # Array-valued globals were loaded from the validated sibling copies above.
    # Runtime emulator reads and the calibration definitions use the local,
    # frozen analysis inputs copied with this posterior.
    post.ARTIFACTS = LOCAL_ARTIFACTS
    post.DATA = load_calibration_data(LOCAL_ARTIFACTS / CALIBRATION_TABLE)
    with (LOCAL_ARTIFACTS / CALIBRATION_TABLE).open(newline="") as stream:
        post.ROWS = list(csv.DictReader(stream))
    return post


def chain_paths() -> list[Path]:
    return [
        LOCAL_ARTIFACTS / f"posterior_{FIT_TAG}_chain{chain}.npz"
        for chain in range(CHAIN_COUNT)
    ]


def posterior_draws(post, draws_per_chain: int):
    draws = []
    locations = []
    for chain, path in enumerate(chain_paths()):
        with np.load(path) as fit:
            c_mu = fit["walker_c_mu"]
            c_w = fit["walker_c_w"]
            if c_mu.shape[:2] != c_w.shape[:2]:
                raise ValueError(f"coordinate shape mismatch in {path.name}")
            flat_rows = np.linspace(
                0, c_mu.shape[0] * c_mu.shape[1] - 1,
                draws_per_chain,
                dtype=int,
            )
            for flat_row in flat_rows:
                walker, iteration = np.unravel_index(flat_row, c_mu.shape[:2])
                draws.append((c_mu[walker, iteration], c_w[walker, iteration]))
                locations.append(
                    {"chain": chain, "walker": int(walker), "iteration": int(iteration)}
                )
    if len(draws) != CHAIN_COUNT * draws_per_chain:
        raise RuntimeError("did not load the balanced posterior draw set")
    return draws, locations


def inverse_transform(values: np.ndarray, transform: str) -> np.ndarray:
    if transform == "log":
        return np.exp(values)
    if transform == "logit":
        return 1.0 / (1.0 + np.exp(-np.clip(values, -40.0, 40.0)))
    if transform == "asinh":
        return np.sinh(values)
    return values


def posterior_predictive(post, draws, predictive_draws: int):
    moments = []
    for number, draw in enumerate(draws, 1):
        mean, covariance = post.synthetic_moments(*draw)
        moments.append((mean, np.diag(covariance + post.V_OMIT)))
        if number % 10 == 0:
            print(f"posterior-predictive moments: {number}/{len(draws)}", flush=True)

    means = np.asarray([item[0] for item in moments])
    variances = np.asarray([item[1] for item in moments])
    rng = np.random.default_rng(20260828)
    samples = means[:, :, None] + np.sqrt(variances[:, :, None]) * rng.normal(
        size=(*means.shape, predictive_draws)
    )
    samples = samples.transpose(1, 0, 2).reshape(means.shape[1], -1)

    rows = []
    for index, source in enumerate(post.ROWS):
        values = inverse_transform(samples[index], source["transform"])
        observed = float(source["value"])
        low, median, high = np.quantile(values, (0.05, 0.50, 0.95))
        rows.append(
            {
                **source,
                "observed": observed,
                "predictive_low": float(low),
                "predictive_median": float(median),
                "predictive_high": float(high),
                "observed_percentile": float(100 * np.mean(values <= observed)),
                "covered": bool(low <= observed <= high),
            }
        )
    return rows


def reconstructed_populations(post, draws):
    residuals = post.patient_residuals(seed=20260906)
    uniforms = (np.arange(post.N_PATIENTS) + 0.5) / post.N_PATIENTS
    rng = np.random.default_rng(20260906)
    populations = []
    recovered = []
    for number, draw in enumerate(draws, 1):
        z_mu, z_w = post.recover(*draw, rng)
        recovered.append((z_mu, z_w))
        candidates, indices = post.outputs_from_z(z_mu, z_w, residuals, uniforms)
        populations.append(candidates[indices])
        if number % 10 == 0:
            print(f"reconstructed populations: {number}/{len(draws)}", flush=True)
    return populations, recovered


def parameter_learning(post, recovered):
    mu, log_omega = zip(
        *(post.parameters_from_z(z_mu, z_w) for z_mu, z_w in recovered)
    )
    mu = np.asarray(mu)
    log_omega = np.asarray(log_omega)
    prior_sd = {
        "center": np.sqrt(np.diag(post.SIGMA_MU)),
        "width": np.sqrt(np.diag(post.SIGMA_W)),
    }
    held = set(post.HELD)
    rows = []
    for index, name in enumerate(post.PARAM_NAMES):
        if index in held:
            continue
        center = (mu[:, index] - post.MU0[index]) / prior_sd["center"][index]
        width = (
            (log_omega[:, index] - post.LOG_OMEGA0[index])
            / prior_sd["width"][index]
        )
        width_factor = np.exp(log_omega[:, index] - post.LOG_OMEGA0[index])
        center_interval = np.quantile(center, POSTERIOR_INTERVAL)
        width_interval = np.quantile(width, POSTERIOR_INTERVAL)
        factor_interval = np.quantile(width_factor, POSTERIOR_INTERVAL)
        center_shift = float(center.mean())
        width_shift = float(width.mean())
        center_contraction = float(1.0 - center.var(ddof=1))
        width_contraction = float(1.0 - width.var(ddof=1))
        rows.append(
            {
                "parameter": name,
                "center_shift": center_shift,
                "center_q05": float(center_interval[0]),
                "center_median": float(center_interval[1]),
                "center_q95": float(center_interval[2]),
                "center_contraction": center_contraction,
                "width_shift": width_shift,
                "width_q05": float(width_interval[0]),
                "width_median": float(width_interval[1]),
                "width_q95": float(width_interval[2]),
                "width_contraction": width_contraction,
                "width_factor_q05": float(factor_interval[0]),
                "width_factor_median": float(factor_interval[1]),
                "width_factor_q95": float(factor_interval[2]),
                "center_score": abs(center_shift) + max(center_contraction, 0.0),
                "width_score": abs(width_shift) + max(width_contraction, 0.0),
            }
        )
    return rows


def write_learning_csv(rows, path: Path):
    fields = [key for key in rows[0] if not key.endswith("_score")]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows({key: row[key] for key in fields} for row in rows)


def tex_parameter(name: str) -> str:
    return r"\texttt{" + name.replace("_", r"\_\allowbreak{}") + "}"


def signed(value: float) -> str:
    return f"{value:+.2f}"


def write_learning_table(rows, path: Path):
    ordered = sorted(rows, key=lambda row: row["parameter"].lower())
    lines = [
        r"\begingroup",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3pt}",
        r"\begin{longtable}{@{}r>{\raggedright\arraybackslash}p{0.20\linewidth}>{\raggedright\arraybackslash}p{0.105\linewidth}rrrrrr@{}}",
        r"\caption{Complete prior-to-posterior population-parameter learning inventory. Center shifts and 90\% intervals are in marginal prior standard-deviation units on the modeled log or logit coordinate. Variance contraction is $1-\operatorname{Var}_{\mathrm{post}}/\operatorname{Var}_{\mathrm{prior}}$; negative values indicate expansion. Width factors are posterior-to-prior ratios of the between-patient standard deviation $\omega_j$. The asserted initial tumor diameter is not estimated and is omitted. \chaserevision{Equation symbols link parameter identifiers to the displayed equations, with subtype indices expanded. A dash indicates that no separate symbol is assigned in those equations.}}",
        r"\label{tab:posterior-parameter-learning}\\",
        r"\toprule",
        r"\# & Parameter & \chaserevision{Equation symbol} & \multicolumn{3}{c}{Population center} & \multicolumn{3}{c}{Between-patient width} \\",
        r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}",
        r"& & & Shift & 90\% interval & Var. contr. & Factor & 90\% interval & Var. contr. \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{9}{l}{\tablename\ \thetable{} (continued)}\\",
        r"\toprule",
        r"\# & Parameter & \chaserevision{Equation symbol} & \multicolumn{3}{c}{Population center} & \multicolumn{3}{c}{Between-patient width} \\",
        r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}",
        r"& & & Shift & 90\% interval & Var. contr. & Factor & 90\% interval & Var. contr. \\",
        r"\midrule",
        r"\endhead",
        r"\midrule",
        r"\multicolumn{9}{r}{Continued on next page}\\",
        r"\endfoot",
        r"\bottomrule",
        r"\endlastfoot",
    ]
    for number, row in enumerate(ordered, 1):
        lines.append(
            f"{number} & {tex_parameter(row['parameter'])} & "
            f"{tex_equation_symbol(row['parameter'])} & "
            f"{signed(row['center_shift'])} & "
            f"{signed(row['center_q05'])}--{signed(row['center_q95'])} & "
            f"{signed(row['center_contraction'])} & "
            f"{row['width_factor_median']:.2f} & "
            f"{row['width_factor_q05']:.2f}--{row['width_factor_q95']:.2f} & "
            f"{signed(row['width_contraction'])} \\\\"
        )
    lines.append(r"\end{longtable}")
    lines.append(r"\endgroup")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def external_validation(post, recovered, source: Path):
    observed_log = np.loadtxt(source, delimiter=",")
    if observed_log.ndim != 2 or observed_log.shape[1] != 2:
        raise ValueError(f"expected paired log10 CD8/CD163 points in {source}")
    observed = 10.0**observed_log
    observed_density = np.asarray(
        (
            observed[:, 0].mean(),
            observed[:, 0].std(ddof=1),
            np.median(observed[:, 0]),
            *np.quantile(observed[:, 1], EXTERNAL_QUANTILES),
        )
    )
    observed_correlation = float(np.corrcoef(observed_log.T)[0, 1])

    rng = np.random.default_rng(20260907)
    cohorts = []
    density_statistics = []
    total_tam_statistics = []
    correlations = []
    for z_mu, z_w in recovered:
        residuals = rng.normal(size=(post.N_PATIENTS, post.P)) @ post.L_R.T
        outputs, indices = post.outputs_from_z(
            z_mu, z_w, residuals, rng.random(len(observed))
        )
        outputs = outputs[indices]
        cd8 = outputs[:, 2]
        total_tam = outputs[:, 18]
        m2 = total_tam / (1.0 + outputs[:, 14])
        cohort = np.column_stack((cd8, m2, total_tam))
        cohorts.append(cohort)
        density_statistics.append(
            np.asarray(
                (
                    cd8.mean(),
                    cd8.std(ddof=1),
                    np.median(cd8),
                    *np.quantile(m2, EXTERNAL_QUANTILES),
                )
            )
        )
        total_tam_statistics.append(
            np.quantile(total_tam, EXTERNAL_QUANTILES)
        )
        correlations.append(np.corrcoef(np.log10(cohort[:, :2]).T)[0, 1])

    density_statistics = np.asarray(density_statistics)
    total_tam_statistics = np.asarray(total_tam_statistics)
    correlations = np.asarray(correlations)
    combined = np.column_stack((np.log10(density_statistics), correlations))
    center = np.median(combined, axis=0)
    scale = np.maximum(np.std(combined, axis=0, ddof=1), 1e-12)
    representative = int(np.argmin(np.sum(((combined - center) / scale) ** 2, axis=1)))
    return {
        "observed_log": observed_log,
        "observed_density": observed_density,
        "observed_correlation": observed_correlation,
        "posterior_density": density_statistics,
        "posterior_total_tam": total_tam_statistics,
        "posterior_correlation": correlations,
        "representative_cohort": cohorts[representative],
        "digitized_points": len(observed),
    }


def write_external_table(external, path: Path):
    labels = (
        "CD8 mean",
        "CD8 SD",
        "CD8 median",
        "CD163 q25",
        "CD163 median",
        "CD163 q75",
    )
    posterior = np.quantile(
        external["posterior_density"], POSTERIOR_INTERVAL, axis=0
    )
    total_tam = np.quantile(
        external["posterior_total_tam"], POSTERIOR_INTERVAL, axis=0
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            (
                "metric",
                "observed",
                "posterior_q05",
                "posterior_median",
                "posterior_q95",
                "total_tam_sensitivity_q05",
                "total_tam_sensitivity_median",
                "total_tam_sensitivity_q95",
            )
        )
        for index, label in enumerate(labels):
            sensitivity = total_tam[:, index - 3] if index >= 3 else ("", "", "")
            writer.writerow(
                (
                    label,
                    external["observed_density"][index],
                    posterior[0, index],
                    posterior[1, index],
                    posterior[2, index],
                    *sensitivity,
                )
            )
        correlation = np.quantile(
            external["posterior_correlation"], POSTERIOR_INTERVAL
        )
        writer.writerow(
            (
                "log-density correlation",
                external["observed_correlation"],
                correlation[0],
                correlation[1],
                correlation[2],
                "",
                "",
                "",
            )
        )


def write_external_tex(external, path: Path):
    labels = (
        r"CD8 mean (cells/mm$^2$)",
        r"CD8 SD (cells/mm$^2$)",
        r"CD8 median (cells/mm$^2$)",
        r"CD163 Q1 (cells/mm$^2$)",
        r"CD163 median (cells/mm$^2$)",
        r"CD163 Q3 (cells/mm$^2$)",
    )
    posterior = np.quantile(
        external["posterior_density"], POSTERIOR_INTERVAL, axis=0
    )
    total_tam = np.quantile(
        external["posterior_total_tam"], POSTERIOR_INTERVAL, axis=0
    )
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Independent assessment against the digitized Sivakumar et al. Figure 6a cohort. Predictive entries are posterior medians with 90\% posterior-predictive intervals. Total TAM is a sensitivity mapping for the three CD163 rows.}",
        r"\label{tab:external-sivakumar}",
        r"\begin{tabular}{lrrr}",
        r"\toprule",
        r"Statistic & Observed & Model CD8/M2 & Total-TAM sensitivity \\",
        r"\midrule",
    ]
    for index, label in enumerate(labels):
        model = f"{posterior[1, index]:.1f} ({posterior[0, index]:.1f}--{posterior[2, index]:.1f})"
        sensitivity = "--"
        if index >= 3:
            j = index - 3
            sensitivity = (
                f"{total_tam[1, j]:.1f} "
                f"({total_tam[0, j]:.1f}--{total_tam[2, j]:.1f})"
            )
        lines.append(
            f"{label} & {external['observed_density'][index]:.1f} & "
            f"{model} & {sensitivity} \\\\"
        )
    correlation = np.quantile(
        external["posterior_correlation"], POSTERIOR_INTERVAL
    )
    lines.extend(
        (
            r"\midrule",
            "Log-density correlation & "
            f"{external['observed_correlation']:.3f} & "
            f"{correlation[1]:.3f} ({correlation[0]:.3f}--{correlation[2]:.3f}) & -- \\\\",
            r"\bottomrule",
            r"\end{tabular}",
            r"\end{table}",
        )
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def write_response_sensitivity(categories, path: Path):
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Sensitivity of descriptive incremental-nivolumab response categories to the practical-change threshold. Entries are posterior medians of the patient fraction with 90\% posterior intervals.}",
        r"\label{tab:response-threshold-sensitivity}",
        r"\begin{tabular}{rrrr}",
        r"\toprule",
        r"Threshold & Unfavorable & Neutral & Favorable \\",
        r"\midrule",
    ]
    for key, label in (("10pct", "10"), ("20pct", "20"), ("50pct", "50")):
        interval = 100.0 * np.quantile(categories[key], POSTERIOR_INTERVAL, axis=0)
        cells = [
            f"{interval[1, i]:.1f}\\% ({interval[0, i]:.1f}--{interval[2, i]:.1f}\\%)"
            for i in range(3)
        ]
        lines.append(f"{label}\\% & {cells[0]} & {cells[1]} & {cells[2]} \\\\")
    lines.extend((r"\bottomrule", r"\end{tabular}", r"\end{table}"))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def interval_summary(values: np.ndarray) -> dict:
    summaries = np.quantile(values, POSTERIOR_INTERVAL, axis=0)
    labels = ("q10", "median", "q90")
    return {
        label: {
            "posterior_q05": float(summaries[0, index]),
            "posterior_median": float(summaries[1, index]),
            "posterior_q95": float(summaries[2, index]),
        }
        for index, label in enumerate(labels)
    }


def population_results(populations):
    baseline = {}
    for feature in BASELINE_FEATURES:
        values = np.asarray(
            [
                np.quantile(population[:, feature["index"]], POPULATION_QUANTILES)
                for population in populations
            ]
        )
        baseline[feature["label"]] = values

    treatment = {}
    for endpoint in TREATMENT_ENDPOINTS:
        treatment[endpoint["label"]] = {
            "gvax": np.asarray(
                [
                    np.quantile(population[:, endpoint["gvax"]], POPULATION_QUANTILES)
                    for population in populations
                ]
            ),
            "nivo": np.asarray(
                [
                    np.quantile(population[:, endpoint["nivo"]], POPULATION_QUANTILES)
                    for population in populations
                ]
            ),
        }

    deltas = [
        np.log2(
            (population[:, 32] / population[:, 37])
            / (population[:, 26] / population[:, 30])
        )
        for population in populations
    ]
    delta_quantiles = np.asarray(
        [np.quantile(delta, POPULATION_QUANTILES) for delta in deltas]
    )
    categories = {}
    for threshold in (0.10, 0.20, 0.50):
        lower, upper = np.log2(1.0 - threshold), np.log2(1.0 + threshold)
        categories[f"{int(100 * threshold)}pct"] = np.asarray(
            [
                (
                    np.mean(delta < lower),
                    np.mean((delta >= lower) & (delta <= upper)),
                    np.mean(delta > upper),
                )
                for delta in deltas
            ]
        )
    return baseline, treatment, deltas, delta_quantiles, categories


def set_style():
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.5,
            "axes.linewidth": 0.7,
            "pdf.fonttype": 42,
        }
    )


def clean_axis(ax, grid_axis="x"):
    ax.spines[["top", "right"]].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color="#E8EBEF", linewidth=0.7, zorder=0)
    ax.tick_params(width=0.7)


def figure_ppc(rows, output: Path):
    fig = plt.figure(figsize=(7.2, 4.15))
    grid = fig.add_gridspec(1, 2, width_ratios=(2.6, 1.0), wspace=0.36)
    ax = fig.add_subplot(grid[0, 0])
    cover_ax = fig.add_subplot(grid[0, 1])

    x = np.arange(len(rows))
    percentiles = np.asarray([row["observed_percentile"] for row in rows])
    covered = np.asarray([row["covered"] for row in rows])
    ax.axhspan(5, 95, color=LIGHT_BLUE, alpha=0.62, zorder=0)
    ax.axhline(50, color=GRAY, linewidth=0.8, linestyle="--", zorder=1)
    ax.scatter(x[covered], percentiles[covered], s=13, color=BLUE, zorder=3)
    ax.scatter(x[~covered], percentiles[~covered], s=18, color=RED, zorder=4)
    ax.set_ylim(-2, 102)
    ax.set_xlim(-2, len(rows) + 1)
    ax.set_ylabel("Observed value in predictive distribution (%)")
    ax.set_xlabel("Calibration statistic")
    ax.set_yticks((0, 25, 50, 75, 100))
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    clean_axis(ax, grid_axis="y")

    starts = []
    labels = []
    for key, label in SCENARIOS:
        positions = [i for i, row in enumerate(rows) if row["scenario"] == key]
        if not positions:
            continue
        starts.append((positions[0], positions[-1]))
        labels.append(label)
    for (_, end), (next_start, _) in zip(starts[:-1], starts[1:]):
        ax.axvline((end + next_start) / 2, color="#B9C0C8", linewidth=0.7)
    for group_number, ((start, end), label) in enumerate(zip(starts, labels)):
        ax.text(
            (start + end) / 2,
            102.5 + 7.0 * (group_number % 2),
            label,
            ha="center",
            va="bottom",
            fontsize=6.9,
            clip_on=False,
        )
    ax.text(-0.12, 1.12, "A", transform=ax.transAxes, fontweight="bold", fontsize=11)

    coverage_rows = []
    for key, label in SCENARIOS:
        selected = [row["covered"] for row in rows if row["scenario"] == key]
        coverage_rows.append((label, int(sum(selected)), len(selected)))
    coverage_rows.append(("Overall", int(sum(covered)), len(covered)))
    y = np.arange(len(coverage_rows))[::-1]
    fractions = np.asarray([number / total for _, number, total in coverage_rows])
    colors = [BLUE] * (len(coverage_rows) - 1) + [GREEN]
    cover_ax.barh(y, fractions, height=0.55, color=colors, zorder=2)
    cover_ax.axvline(0.90, color=GRAY, linewidth=0.8, linestyle="--")
    cover_ax.set_yticks(y, [label for label, _, _ in coverage_rows])
    cover_ax.set_xlim(0, 1.16)
    cover_ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    cover_ax.set_xlabel("90% interval coverage")
    cover_ax.tick_params(axis="y", length=0)
    clean_axis(cover_ax, grid_axis="x")
    for yi, fraction, (_, number, total) in zip(y, fractions, coverage_rows):
        cover_ax.text(
            fraction + 0.025,
            yi,
            f"{number}/{total}",
            va="center",
            ha="left",
            fontsize=7.5,
        )
    cover_ax.text(
        -0.14, 1.12, "B", transform=cover_ax.transAxes, fontweight="bold", fontsize=11
    )

    fig.subplots_adjust(left=0.09, right=0.975, bottom=0.16, top=0.80)
    fig.savefig(output)
    plt.close(fig)


def figure_parameter_learning(rows, output: Path):
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 7.1), sharex=True)
    specifications = (
        (
            "center",
            "Population centers",
            BLUE,
            "center_median",
            "center_q05",
            "center_q95",
            "center_score",
        ),
        (
            "width",
            "Between-patient widths",
            ORANGE,
            "width_median",
            "width_q05",
            "width_q95",
            "width_score",
        ),
    )
    for number, (ax, spec) in enumerate(zip(axes, specifications)):
        _, title, color, median_key, low_key, high_key, score_key = spec
        selected = sorted(rows, key=lambda row: row[score_key], reverse=True)[:10]
        selected.reverse()
        y = np.arange(len(selected))
        medians = np.asarray([row[median_key] for row in selected])
        lows = np.asarray([row[low_key] for row in selected])
        highs = np.asarray([row[high_key] for row in selected])
        errors = np.vstack((medians - lows, highs - medians))
        ax.axvspan(-1.645, 1.645, color="#EFF1F3", zorder=0)
        ax.axvline(0.0, color="#333333", linewidth=1.2, linestyle="--", zorder=2)
        ax.errorbar(
            medians,
            y,
            xerr=errors,
            fmt="o",
            color=color,
            markersize=4.2,
            linewidth=1.5,
            capsize=0,
            zorder=3,
        )
        ax.set_yticks(
            y,
            [
                PARAMETER_LABELS.get(
                    row["parameter"], row["parameter"].replace("_", " ")
                )
                for row in selected
            ],
        )
        ax.tick_params(axis="y", length=0)
        ax.set_title(title, loc="left", pad=5)
        if number == 1:
            ax.set_xlabel("Posterior coordinate (prior SD)")
        ax.text(
            -0.09,
            1.02,
            "AB"[number],
            transform=ax.transAxes,
            fontweight="bold",
            fontsize=10,
        )
        clean_axis(ax, grid_axis="x")
    axes[0].set_xlim(-4.15, 3.05)
    fig.text(
        0.5,
        0.018,
        "Points and bars: posterior median and 90% interval; gray band: marginal prior 90% interval",
        ha="center",
        fontsize=8,
    )
    fig.subplots_adjust(left=0.39, right=0.985, bottom=0.105, top=0.97, hspace=0.28)
    fig.savefig(output)
    plt.close(fig)


def figure_external_validation(external, output: Path):
    fig = plt.figure(figsize=(7.2, 5.7))
    grid = fig.add_gridspec(
        2, 2, height_ratios=(1.0, 1.05), hspace=0.48, wspace=0.34
    )
    scatter_axes = (fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]))
    observed_log = external["observed_log"]
    representative_log = np.log10(external["representative_cohort"][:, :2])
    pooled_x = np.concatenate((observed_log[:, 0], representative_log[:, 0]))
    pooled_y = np.concatenate((observed_log[:, 1], representative_log[:, 1]))
    x_limits = tuple(np.quantile(pooled_x, (0.005, 0.995)) + (-0.08, 0.08))
    y_limits = tuple(np.quantile(pooled_y, (0.005, 0.995)) + (-0.08, 0.08))
    scatter_specs = (
        (observed_log, "Digitized external cohort", BLUE),
        (representative_log, "Representative prediction", ORANGE),
    )
    for number, (ax, (points, title, color)) in enumerate(
        zip(scatter_axes, scatter_specs)
    ):
        ax.scatter(points[:, 0], points[:, 1], s=7, alpha=0.42, color=color)
        ax.set_xlim(x_limits)
        ax.set_ylim(y_limits)
        ax.set_xlabel(r"$\log_{10}$ CD8 cells/mm$^2$")
        ax.set_ylabel(r"$\log_{10}$ CD163 or M2 cells/mm$^2$")
        ax.set_title(title, loc="left", pad=4)
        ax.text(
            0.04,
            0.94,
            f"r = {np.corrcoef(points.T)[0, 1]:.2f}",
            transform=ax.transAxes,
            va="top",
            fontsize=8,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.0},
        )
        ax.text(
            -0.13,
            1.02,
            "AB"[number],
            transform=ax.transAxes,
            fontweight="bold",
            fontsize=10,
        )
        clean_axis(ax, grid_axis="both")

    ax = fig.add_subplot(grid[1, :])
    labels = ("CD8 mean", "CD8 SD", "CD8 median", "CD163 Q1", "CD163 median", "CD163 Q3")
    y = np.arange(len(labels))[::-1]
    posterior = np.quantile(
        external["posterior_density"], POSTERIOR_INTERVAL, axis=0
    )
    errors = np.vstack((posterior[1] - posterior[0], posterior[2] - posterior[1]))
    ax.errorbar(
        posterior[1],
        y,
        xerr=errors,
        fmt="o",
        color=BLUE,
        linewidth=1.5,
        markersize=4,
        label="Model CD8/M2",
        zorder=3,
    )
    total_tam = np.quantile(
        external["posterior_total_tam"], POSTERIOR_INTERVAL, axis=0
    )
    total_errors = np.vstack((total_tam[1] - total_tam[0], total_tam[2] - total_tam[1]))
    ax.errorbar(
        total_tam[1],
        y[3:] - 0.16,
        xerr=total_errors,
        fmt="o",
        color=ORANGE,
        linewidth=1.5,
        markersize=4,
        label="Total-TAM sensitivity",
        zorder=3,
    )
    ax.plot(
        external["observed_density"],
        y + 0.13,
        "D",
        color="#202124",
        markersize=3.8,
        label="Observed",
        zorder=4,
    )
    ax.set_xscale("log")
    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"Cell density (cells/mm$^2$)")
    ax.set_title("External density summaries", loc="left", pad=4)
    ax.text(-0.13, 1.02, "C", transform=ax.transAxes, fontweight="bold", fontsize=10)
    clean_axis(ax, grid_axis="x")

    fig.subplots_adjust(left=0.125, right=0.985, bottom=0.09, top=0.965)
    fig.savefig(output)
    plt.close(fig)


def draw_quantile_intervals(ax, values, color=BLUE, offset=0.0, label=None):
    intervals = np.quantile(values, POSTERIOR_INTERVAL, axis=0)
    y = np.arange(3)[::-1] + offset
    errors = np.vstack((intervals[1] - intervals[0], intervals[2] - intervals[1]))
    ax.errorbar(
        intervals[1],
        y,
        xerr=errors,
        fmt="o",
        markersize=4.0,
        linewidth=1.6,
        capsize=0,
        color=color,
        label=label,
        zorder=3,
    )


def figure_baseline(baseline, output: Path):
    fig, axes = plt.subplots(4, 2, figsize=(7.2, 7.25))
    letters = "ABCDEFGH"
    for number, (ax, feature) in enumerate(zip(axes.flat, BASELINE_FEATURES)):
        values = baseline[feature["label"]]
        draw_quantile_intervals(ax, values)
        ax.set_yticks((2, 1, 0), ("q10", "median", "q90"))
        ax.set_ylim(-0.45, 2.45)
        ax.tick_params(axis="y", length=0)
        if feature.get("percent"):
            ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        if feature.get("scale") == "log" and np.all(values > 0):
            ax.set_xscale("log")
        ax.set_title(feature["label"], loc="left", pad=3)
        ax.text(
            -0.11,
            1.02,
            letters[number],
            transform=ax.transAxes,
            fontweight="bold",
            fontsize=10,
        )
        clean_axis(ax, grid_axis="x")
    fig.text(
        0.5,
        0.018,
        "Patient quantile; point is posterior median and bar is the 90% posterior interval",
        ha="center",
        fontsize=8,
    )
    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.07, top=0.955, hspace=0.76, wspace=0.34)
    fig.savefig(output)
    plt.close(fig)


def figure_treatment(treatment, deltas, categories, output: Path):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.15))
    for number, (ax, endpoint) in enumerate(zip(axes.flat[:3], TREATMENT_ENDPOINTS)):
        values = treatment[endpoint["label"]]
        draw_quantile_intervals(
            ax, values["gvax"], color=BLUE, offset=0.10, label="GVAX + Cy"
        )
        draw_quantile_intervals(
            ax, values["nivo"], color=ORANGE, offset=-0.10, label="+ nivolumab"
        )
        ax.set_yticks((2, 1, 0), ("q10", "median", "q90"))
        ax.set_ylim(-0.45, 2.45)
        ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
        ax.tick_params(axis="y", length=0)
        ax.set_title(endpoint["label"], loc="left", pad=3)
        ax.text(
            -0.11,
            1.02,
            "ABC"[number],
            transform=ax.transAxes,
            fontweight="bold",
            fontsize=10,
        )
        clean_axis(ax, grid_axis="x")
    axes[0, 0].legend(frameon=False, loc="upper right", handletextpad=0.4)

    ax = axes[1, 1]
    pooled_limits = np.quantile(np.concatenate(deltas), (0.0025, 0.9975))
    padding = 0.08 * (pooled_limits[1] - pooled_limits[0])
    grid = np.linspace(pooled_limits[0] - padding, pooled_limits[1] + padding, 350)
    cdfs = np.asarray(
        [
            np.searchsorted(np.sort(delta), grid, side="right") / len(delta)
            for delta in deltas
        ]
    )
    cdf_interval = np.quantile(cdfs, POSTERIOR_INTERVAL, axis=0)
    ax.fill_between(grid, cdf_interval[0], cdf_interval[2], color=LIGHT_BLUE, alpha=0.9)
    ax.plot(grid, cdf_interval[1], color=BLUE, linewidth=1.8)
    for fold, label in ((0.8, "0.8x"), (1.2, "1.2x")):
        position = np.log2(fold)
        ax.axvline(position, color=GRAY, linewidth=0.8, linestyle="--")
        ax.text(
            position,
            0.965,
            label,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=7,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.7},
        )
    ax.set_ylim(0, 1)
    ax.set_xlim(grid[0], grid[-1])
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_xlabel(r"Paired $log_2$ fold change in CD8/Treg")
    ax.set_ylabel("Cumulative patient fraction")
    ax.set_title("Incremental nivolumab effect", loc="left", pad=3)
    clean_axis(ax, grid_axis="both")
    ax.text(-0.11, 1.02, "D", transform=ax.transAxes, fontweight="bold", fontsize=10)

    category_intervals = np.quantile(
        categories["20pct"], POSTERIOR_INTERVAL, axis=0
    )
    category_text = []
    for label, index in (("Unfavorable", 0), ("Neutral", 1), ("Favorable", 2)):
        category_text.append(
            f"{label}: {100 * category_intervals[1, index]:.0f}% "
            f"({100 * category_intervals[0, index]:.0f}-{100 * category_intervals[2, index]:.0f}%)"
        )
    ax.text(
        0.97,
        0.05,
        "\n".join(category_text),
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7,
        bbox={"facecolor": "white", "edgecolor": "#D7DBE0", "pad": 3.0},
    )

    fig.text(
        0.5,
        0.018,
        "A-C: patient quantiles; points are posterior medians and bars are 90% posterior intervals",
        ha="center",
        fontsize=8,
    )
    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.09, top=0.955, hspace=0.60, wspace=0.34)
    fig.savefig(output)
    plt.close(fig)


def git_state(path: Path) -> dict:
    commit = subprocess.check_output(
        ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
    ).strip()
    dirty = bool(
        subprocess.check_output(
            ["git", "-C", str(path), "status", "--porcelain"], text=True
        ).strip()
    )
    return {"commit": commit, "dirty": dirty}


def build_summary(
    post,
    posterior_release,
    artifact_hashes,
    bayes_vpop_paper_root,
    locations,
    ppc_rows,
    baseline,
    treatment,
    delta_quantiles,
    categories,
    learning,
    external,
):
    coverage = {}
    for key, _ in SCENARIOS:
        selected = [row["covered"] for row in ppc_rows if row["scenario"] == key]
        coverage[key] = {"covered": int(sum(selected)), "total": len(selected)}
    coverage["overall"] = {
        "covered": int(sum(row["covered"] for row in ppc_rows)),
        "total": len(ppc_rows),
    }

    category_labels = ("unfavorable", "neutral", "favorable")
    category_intervals = {
        threshold: np.quantile(values, POSTERIOR_INTERVAL, axis=0)
        for threshold, values in categories.items()
    }

    def shift_counts(key):
        magnitudes = np.abs([row[key] for row in learning])
        return {
            "at_least_1_prior_sd": int(np.sum(magnitudes >= 1.0)),
            "0.5_to_1_prior_sd": int(np.sum((magnitudes >= 0.5) & (magnitudes < 1.0))),
            "less_than_0.5_prior_sd": int(np.sum(magnitudes < 0.5)),
        }

    top_center = sorted(
        learning, key=lambda row: row["center_score"], reverse=True
    )[:12]
    top_width = sorted(
        learning, key=lambda row: row["width_score"], reverse=True
    )[:12]
    external_density = np.quantile(
        external["posterior_density"], POSTERIOR_INTERVAL, axis=0
    )
    external_total_tam = np.quantile(
        external["posterior_total_tam"], POSTERIOR_INTERVAL, axis=0
    )
    external_correlation = np.quantile(
        external["posterior_correlation"], POSTERIOR_INTERVAL
    )
    return {
        "schema_version": 1,
        "status": "production_93-statistic_fit",
        "valid_for_inference": True,
        "fit_tag": FIT_TAG,
        "posterior_release": posterior_release,
        "source": {
            "bayes_vpop_paper": git_state(bayes_vpop_paper_root),
            "pdac_numpy_sha256": sha256(bayes_vpop_paper_root / "tools" / "pdac_numpy.py"),
            "external_sivakumar_digitization_sha256": sha256(
                bayes_vpop_paper_root / "data" / "fig6_savikumar.csv"
            ),
            "artifacts": artifact_hashes,
        },
        "posterior_evaluation": {
            "chains": CHAIN_COUNT,
            "draws_per_chain": len(locations) // CHAIN_COUNT,
            "population_size_per_draw": post.N_PATIENTS,
            "posterior_draw_locations": locations,
            "seeds": {
                "posterior_predictive": 20260828,
                "patient_residuals": 20260906,
                "omitted_coordinate_recovery": 20260906,
                "external_validation_cohort": 20260907,
            },
        },
        "posterior_predictive_coverage_90pct": coverage,
        "external_sivakumar_assessment": {
            "digitized_paired_points": external["digitized_points"],
            "density_metrics": {
                label: {
                    "observed": float(external["observed_density"][index]),
                    "posterior_q05": float(external_density[0, index]),
                    "posterior_median": float(external_density[1, index]),
                    "posterior_q95": float(external_density[2, index]),
                }
                for index, label in enumerate(
                    (
                        "CD8_mean",
                        "CD8_SD",
                        "CD8_median",
                        "CD163_q25",
                        "CD163_median",
                        "CD163_q75",
                    )
                )
            },
            "total_TAM_sensitivity_for_CD163": {
                label: {
                    "posterior_q05": float(external_total_tam[0, index]),
                    "posterior_median": float(external_total_tam[1, index]),
                    "posterior_q95": float(external_total_tam[2, index]),
                }
                for index, label in enumerate(("q25", "median", "q75"))
            },
            "log_density_correlation": {
                "observed": external["observed_correlation"],
                "posterior_q05": float(external_correlation[0]),
                "posterior_median": float(external_correlation[1]),
                "posterior_q95": float(external_correlation[2]),
            },
            "qualification": "Figure 6a was digitized; summaries are approximate and the external CD163 assay is not identical to the fitted macrophage phenotype.",
        },
        "parameter_learning": {
            "parameters_estimated": len(learning),
            "selection_score": "absolute posterior mean shift plus nonnegative variance contraction",
            "center_shift_counts": shift_counts("center_shift"),
            "width_shift_counts": shift_counts("width_shift"),
            "median_center_variance_contraction": float(
                np.median([row["center_contraction"] for row in learning])
            ),
            "median_width_variance_contraction": float(
                np.median([row["width_contraction"] for row in learning])
            ),
            "width_factor_across_parameters": dict(
                zip(
                    ("q05", "median", "q95"),
                    map(
                        float,
                        np.quantile(
                            [row["width_factor_median"] for row in learning],
                            POSTERIOR_INTERVAL,
                        ),
                    ),
                )
            ),
            "top_center_updates": [
                {
                    "parameter": row["parameter"],
                    "standardized_shift": row["center_shift"],
                    "variance_contraction": row["center_contraction"],
                }
                for row in top_center
            ],
            "top_width_updates": [
                {
                    "parameter": row["parameter"],
                    "standardized_shift": row["width_shift"],
                    "width_factor_median": row["width_factor_median"],
                    "variance_contraction": row["width_contraction"],
                }
                for row in top_width
            ],
        },
        "baseline_patient_quantiles": {
            label: interval_summary(values) for label, values in baseline.items()
        },
        "treated_patient_quantiles": {
            label: {arm: interval_summary(values) for arm, values in arms.items()}
            for label, arms in treatment.items()
        },
        "incremental_nivolumab_cd8_treg_log2_fold_change": {
            "patient_quantiles": interval_summary(delta_quantiles),
            "response_categories": {
                threshold: {
                    label: {
                        "posterior_q05": float(interval[0, index]),
                        "posterior_median": float(interval[1, index]),
                        "posterior_q95": float(interval[2, index]),
                    }
                    for index, label in enumerate(category_labels)
                }
                for threshold, interval in category_intervals.items()
            },
            "thresholds": {
                "unfavorable": "fold change < 0.8",
                "neutral": "0.8 <= fold change <= 1.2",
                "favorable": "fold change > 1.2",
            },
        },
        "limitations": [
            "The production fit and current canonical corpus both contain 93 statistics after exclusion of the baseline MDSC target.",
            "The emulator does not contain untreated day-21 immune readouts, so the defined GVAX-versus-untreated day-21 immune contrast cannot be calculated from this fit.",
            "Patient-level values are summarized within each posterior population; patients from different posterior populations are not pooled for inference.",
        ],
    }


def main():
    posterior_release = require_ready()
    args = parse_args()
    bayes_vpop_paper_root = args.bayes_vpop_paper_root.resolve()
    hashes = require_inputs(bayes_vpop_paper_root)
    post = import_bayes_vpop_paper(bayes_vpop_paper_root)
    draws, locations = posterior_draws(post, args.draws_per_chain)
    print(f"loaded {len(draws)} balanced posterior states from four chains", flush=True)

    ppc_rows = posterior_predictive(post, draws, args.predictive_draws)
    populations, recovered = reconstructed_populations(post, draws)
    learning = parameter_learning(post, recovered)
    external = external_validation(
        post, recovered, bayes_vpop_paper_root / "data" / "fig6_savikumar.csv"
    )
    baseline, treatment, deltas, delta_quantiles, categories = population_results(
        populations
    )

    set_style()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    outputs = (
        args.output_dir / "posterior_predictive_check.pdf",
        args.output_dir / "parameter_learning.pdf",
        args.output_dir / "baseline_heterogeneity.pdf",
        args.output_dir / "external_sivakumar.pdf",
    )
    figure_ppc(ppc_rows, outputs[0])
    figure_parameter_learning(learning, outputs[1])
    figure_baseline(baseline, outputs[2])
    figure_external_validation(external, outputs[3])
    write_learning_csv(learning, args.learning_csv)
    write_learning_table(learning, args.learning_table)
    write_external_table(external, args.external_table)
    write_external_tex(external, args.external_tex)
    summary = build_summary(
        post,
        posterior_release,
        hashes,
        bayes_vpop_paper_root,
        locations,
        ppc_rows,
        baseline,
        treatment,
        delta_quantiles,
        categories,
        learning,
        external,
    )
    summary["emulator_treatment_screening"] = {
        "status": "not_used_for_manuscript_treatment_results",
        "treated_patient_quantiles": summary.pop("treated_patient_quantiles"),
        "incremental_nivolumab_cd8_treg_log2_fold_change": summary.pop(
            "incremental_nivolumab_cd8_treg_log2_fold_change"
        ),
    }
    summary["limitations"] = [
        limitation
        for limitation in summary["limitations"]
        if "untreated day-21 immune readouts" not in limitation
    ]
    exact_numbers = PAPER / "exact_treatment_numbers.json"
    if exact_numbers.exists():
        exact_record = json.loads(exact_numbers.read_text())
        exact_fit_tag = exact_record.get("posterior_release", {}).get("fit_tag")
        if exact_fit_tag != posterior_release["fit_tag"]:
            raise ValueError(
                "existing exact treatment record belongs to a different posterior"
            )
        summary["treatment_analysis"] = {
            "status": "exact_qsp_treatment_analysis",
            "numerical_record": str(exact_numbers.relative_to(ROOT)),
            "sha256": sha256(exact_numbers),
            "campaign_tag": exact_record["provenance"]["reduction_summary"][
                "campaign_tag"
            ],
            "population_size_per_draw": exact_record["population_size_per_draw"],
            "n_posterior_populations": exact_record["n_posterior_populations"],
        }
    else:
        summary["treatment_analysis"] = {
            "status": "pending_exact_qsp_treatment_analysis"
        }
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        "saved:\n  "
        + "\n  ".join(
            str(path)
            for path in (
                *outputs,
                args.learning_csv,
                args.learning_table,
                args.external_table,
                args.external_tex,
                args.summary,
            )
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
