#!/usr/bin/env python3
"""Posterior-independent ablation of CCL5/CCR5-specific Treg recruitment.

The intervention is deliberately functional rather than structural:
``k_CCR5_Treg_rec = 0``.  Every other parameter, including the CCL5 source and
clearance parameters, is held at the same patient value.  This isolates the
edge whose removal is proposed by cut C05 before source code is deleted.

The cohort is a deterministic draw from the between-patient prior saved by the
campaign's ``prior`` rung.  Candidates are screened with the full model and the
first N that solve in every paper arm are frozen by candidate index in the JSON
report.  No fitted virtual population or joint posterior is read.

Run with the environment that provides qsp-hpc-tools, for example::

    ../qsp-hpc-tools/.venv/bin/python scripts/run_c05_ablation.py \
        --binary /tmp/qsp-build/qsp_sim \
        --prior artifacts/rockfish-mirror-2026-08/prior/prior.npz \
        --rows artifacts/rockfish-mirror-2026-08/problem/rows.csv \
        --readouts artifacts/rockfish-mirror-2026-08/corpus/readouts.json \
        --output paper/c05-ablation.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist
from typing import Any, Iterable

import numpy as np
import yaml

from qsp_hpc.cpp.runner import CppRunner


SEED = 20260821
ABLATION_PARAMETER = "k_CCR5_Treg_rec"
ABLATION_VALUE = 0.0
DEFAULT_N = 128
DEFAULT_CANDIDATES = 384
DEFAULT_WORKERS = 10

ARMS = {
    "baseline_no_treatment": 1.0,
    "clinical_progression": 365.0,
    "gvax_neoadjuvant_zheng2022": 21.0,
    "gvax_nivo_neoadjuvant_zheng2022": 30.0,
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": 30.0,
}

SCENARIO_ALIAS = {
    "baseline_no_treatment": "baseline_no_treatment",
    "clinical_progression": "clinical_progression",
    "gvax_neoadjuvant": "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant": "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant":
        "gvax_nivo_urelumab_neoadjuvant_heumann2023",
}

# The exact state closure used by the paper's generated observable module.
STATES = (
    "V_C.CD8", "V_C.nCD8", "V_T.C1", "V_T.CCL2", "V_T.CD8",
    "V_T.CD8_TLA", "V_T.CD8_TLA_act", "V_T.CD8_exh", "V_T.CD8_pex",
    "V_T.CD8_vic", "V_T.C_x", "V_T.IL10", "V_T.IL6", "V_T.MDSC",
    "V_T.Mac_M1", "V_T.Mac_M2", "V_T.Th", "V_T.Th_exh",
    "V_T.Treg", "V_T.VEGF", "V_T.apCAF", "V_T.cDC1", "V_T.cDC2",
    "V_T.collagen", "V_T.iCAF", "V_T.mcDC1", "V_T.mcDC2",
    "V_T.myCAF", "V_T.qPSC",
)

CONTRAST_OUTPUTS = {
    "CD4": ("V_T.Th", "V_T.Th_exh"),
    "CD8": ("V_T.CD8", "V_T.CD8_exh", "V_T.CD8_pex", "V_T.CD8_vic"),
    "CD8_exhausted": ("V_T.CD8_exh", "V_T.CD8_pex"),
    "Treg": ("V_T.Treg",),
    "M1": ("V_T.Mac_M1",),
    "M2": ("V_T.Mac_M2",),
}


@dataclass
class RunResult:
    candidate: int
    condition: str
    arm: str
    ok: bool
    elapsed_s: float
    n_steps: int | None = None
    time_days: list[float] | None = None
    state: list[list[float]] | None = None
    error: str | None = None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def natural_patient_draws(prior_path: Path, n: int) -> tuple[np.ndarray, list[str]]:
    """Draw only between-patient variation around the elicited prior centre."""
    prior = np.load(prior_path, allow_pickle=False)
    names = prior["names"].tolist()
    rng = np.random.default_rng(SEED)
    z = rng.standard_normal((n, len(names)))
    latent = (prior["mu_0"][None, :]
              + (z @ prior["L_R"].T) * prior["omega_0"][None, :])
    logit = prior["logit"].astype(bool)
    theta = np.exp(latent)
    theta[:, logit] = 1.0 / (1.0 + np.exp(-latent[:, logit]))
    return theta, names


def run_one(
    *, candidate: int, condition: str, arm: str, theta: np.ndarray,
    names: list[str], binary: Path, model_root: Path, timeout_s: float,
    filter_parameters: bool = False,
    overrides: dict[str, float] | None = None,
    param_xml: Path | None = None,
) -> RunResult:
    params = dict(zip(names, theta.tolist()))
    if condition == "ablated":
        params[ABLATION_PARAMETER] = ABLATION_VALUE
    if overrides:
        params.update(overrides)
    started = time.perf_counter()
    try:
        runner = CppRunner(
            binary, param_xml or model_root / "resources/cpp/param_all.xml",
            scenario_yaml=model_root / f"scenarios/{arm}.yaml",
            drug_metadata_yaml=model_root / "resources/cpp/drug_metadata.yaml",
            healthy_state_yaml=model_root / "resources/cpp/healthy_state.yaml",
        )
        if filter_parameters:
            params = {name: value for name, value in params.items()
                      if name in runner.parameter_names}
        with tempfile.TemporaryDirectory(prefix="c05-ablation-") as work:
            sim = runner.run_one(
                params, ARMS[arm], 24.0, work, timeout_s=timeout_s,
            )
        columns = {name: i for i, name in enumerate(sim.column_names)}
        missing = [name for name in STATES if name not in columns]
        if missing:
            raise RuntimeError(f"simulator omitted states: {missing}")
        state = sim.trajectory[:, [columns[name] for name in STATES]]
        return RunResult(
            candidate, condition, arm, True, time.perf_counter() - started,
            int(sim.n_cvode_steps), sim.time_days.tolist(), state.tolist(),
        )
    except Exception as exc:  # the status mismatch is itself audit evidence
        return RunResult(
            candidate, condition, arm, False, time.perf_counter() - started,
            error=f"{type(exc).__name__}: {exc}",
        )


def run_jobs(jobs: Iterable[dict[str, Any]], workers: int, label: str) -> list[RunResult]:
    jobs = list(jobs)
    out: list[RunResult] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run_one, **job) for job in jobs]
        for done, future in enumerate(as_completed(futures), 1):
            out.append(future.result())
            if done == 1 or done % 50 == 0 or done == len(futures):
                ok = sum(r.ok for r in out)
                print(f"{label}: {done}/{len(futures)} complete, {ok} successful",
                      flush=True)
    return out


def interpolate(result: RunResult, state_name: str, at: float) -> float:
    assert result.ok and result.time_days is not None and result.state is not None
    i = STATES.index(state_name)
    return float(np.interp(at, result.time_days,
                           np.asarray(result.state, dtype=float)[:, i]))


def state_at(result: RunResult, at: float) -> dict[str, float]:
    return {name: interpolate(result, name, at) for name in STATES}


def load_observables(path: Path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("c05_observables", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def compile_readout(code: str, label: str):
    namespace: dict[str, Any] = {"np": np}
    exec(compile(code, label, "exec"), namespace)
    return namespace["compute_observable"]


def target_arm_map(cohorts_path: Path, rows: list[dict[str, str]]) -> dict[str, str]:
    registry = yaml.safe_load(cohorts_path.read_text())
    cohort_scenario = {
        c["cohort_id"]: c["scenarios"][0] for c in registry["cohorts"]
    }
    target_cohort: dict[str, str] = {}
    for row in rows:
        target_cohort.setdefault(row["target_id"], row["cohort_id"])
    return {
        target: SCENARIO_ALIAS[cohort_scenario[cohort]]
        for target, cohort in target_cohort.items()
    }


def observation_sd(rows: list[dict[str, str]]) -> dict[str, float | None]:
    """Natural-scale SD proxy, using reported spread without the posterior."""
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(row["target_id"], []).append(row)
    out: dict[str, float | None] = {}
    for target, group in grouped.items():
        by_stat = {row["stat"]: float(row["value"]) for row in group}
        n = max(int(float(row["n"])) for row in group if row["n"])
        quantiles = {
            float(row["p"]): float(row["value"])
            for row in group if row["stat"] == "quantile" and row["p"]
        }
        if "sd" in by_stat:
            sd = by_stat["sd"]
        elif "se" in by_stat:
            sd = by_stat["se"] * math.sqrt(n)
        elif "iqr" in by_stat:
            sd = by_stat["iqr"] / 1.349
        elif 0.25 in quantiles and 0.75 in quantiles:
            sd = (quantiles[0.75] - quantiles[0.25]) / 1.349
        elif any((1.0 - p) in quantiles for p in quantiles if p < 0.5):
            p = min(p for p in quantiles if p < 0.5 and (1.0 - p) in quantiles)
            z_span = NormalDist().inv_cdf(1.0 - p) - NormalDist().inv_cdf(p)
            sd = (quantiles[1.0 - p] - quantiles[p]) / z_span
        elif "min" in by_stat and "max" in by_stat:
            sd = (by_stat["max"] - by_stat["min"]) / 4.0
        else:
            sd = None
        out[target] = sd if sd is not None and sd > 0 else None
    return out


def evaluate_readout(
    result: RunResult, target: str, spec: dict[str, Any], obs_module,
) -> float:
    if spec["precomposed"]:
        c1_0 = interpolate(result, "V_T.C1", 0.0)
        c1_n = interpolate(result, "V_T.C1", result.time_days[-1])
        dt = result.time_days[-1] - result.time_days[0]
        rate = (math.log(c1_n) - math.log(c1_0)) / dt
        return math.log(2.0) / rate if rate > 0 else float("nan")
    states = state_at(result, float(spec["time"]))
    derived = obs_module.observables(states)
    constants = dict(spec["constants"])
    for name in spec["auxiliary"]:
        if name == "R_total_to_free_IL10":
            constants[name] = 10.0
        else:
            raise KeyError(f"no prior-centre value for auxiliary {name}")
    fn = compile_readout(spec["code"], target)
    return float(fn(float(spec["time"]),
                    {name: derived[name] for name in spec["species"]},
                    constants))


def percentile(values: list[float], q: float) -> float | None:
    finite = np.asarray([v for v in values if np.isfinite(v)], dtype=float)
    return None if finite.size == 0 else float(np.percentile(finite, q))


def summarize(
    *, accepted: list[int], all_runs: list[RunResult], rows_path: Path,
    readouts_path: Path, cohorts_path: Path, observables_path: Path,
    contract_excluded_targets: set[str] | None = None,
    evaluation_excluded_targets: set[str] | None = None,
) -> dict[str, Any]:
    contract_excluded_targets = contract_excluded_targets or set()
    evaluation_excluded_targets = evaluation_excluded_targets or set()
    keyed = {(r.candidate, r.condition, r.arm): r for r in all_runs}
    rows = list(csv.DictReader(rows_path.open()))
    readouts = json.loads(readouts_path.read_text())["readouts"]
    arm_of = target_arm_map(cohorts_path, rows)
    sd_of = observation_sd(rows)
    obs_module = load_observables(observables_path)

    standardized: list[float] = []
    relative: list[float] = []
    per_target: dict[str, Any] = {}
    for target, spec in sorted(readouts.items()):
        if target in evaluation_excluded_targets:
            continue
        arm = arm_of[target]
        abs_z: list[float] = []
        abs_rel: list[float] = []
        for i in accepted:
            full = evaluate_readout(keyed[i, "full", arm], target, spec, obs_module)
            cut = evaluate_readout(keyed[i, "ablated", arm], target, spec, obs_module)
            if np.isfinite(full) and np.isfinite(cut):
                abs_rel.append(abs(cut - full) / max(abs(full), 1e-30))
                if sd_of[target] is not None:
                    abs_z.append(abs(cut - full) / sd_of[target])
        if target not in contract_excluded_targets:
            standardized.extend(abs_z)
            relative.extend(abs_rel)
        per_target[target] = {
            "arm": arm,
            "observation_sd_proxy": sd_of[target],
            "n": len(abs_rel),
            "median_abs_observation_sd": percentile(abs_z, 50),
            "p95_abs_observation_sd": percentile(abs_z, 95),
            "median_abs_relative_change": percentile(abs_rel, 50),
            "p95_abs_relative_change": percentile(abs_rel, 95),
        }

    contrast_pairs = {
        "GVAX_minus_baseline":
            ("gvax_neoadjuvant_zheng2022", "baseline_no_treatment"),
        "GVAX_nivo_minus_GVAX":
            ("gvax_nivo_neoadjuvant_zheng2022",
             "gvax_neoadjuvant_zheng2022"),
    }
    contrasts: dict[str, Any] = {}
    for contrast, (arm_a, arm_b) in contrast_pairs.items():
        contrasts[contrast] = {}
        for output, state_names in CONTRAST_OUTPUTS.items():
            centre: dict[str, float] = {}
            for condition in ("full", "ablated"):
                a = [sum(interpolate(keyed[i, condition, arm_a], s, 21.0)
                         for s in state_names) for i in accepted]
                b = [sum(interpolate(keyed[i, condition, arm_b], s, 0.0 if
                         arm_b == "baseline_no_treatment" else 21.0)
                         for s in state_names) for i in accepted]
                centre[condition] = float(np.median(a) - np.median(b))
            full = centre["full"]
            cut = centre["ablated"]
            rel = abs(cut - full) / max(abs(full), 1e-30)
            contrasts[contrast][output] = {
                **centre,
                "sign_changed": bool(np.sign(full) != np.sign(cut)),
                "relative_change": rel,
                "passes_5pct": bool(np.sign(full) == np.sign(cut) and rel <= 0.05),
            }

    tumour: dict[str, Any] = {}
    for day in (90.0, 365.0):
        changes = []
        for i in accepted:
            full = interpolate(keyed[i, "full", "clinical_progression"],
                               "V_T.C1", day)
            cut = interpolate(keyed[i, "ablated", "clinical_progression"],
                              "V_T.C1", day)
            changes.append(abs(cut - full) / max(abs(full), 1e-30))
        tumour[f"day_{int(day)}"] = {
            "median_abs_relative_change": percentile(changes, 50),
            "p95_abs_relative_change": percentile(changes, 95),
            "max_abs_relative_change": max(changes),
            "passes_5pct_p95": bool(percentile(changes, 95) <= 0.05),
        }

    runtime = {
        condition: {
            "median_seconds_per_arm": percentile(
                [r.elapsed_s for r in all_runs if r.condition == condition], 50),
            "total_seconds": sum(r.elapsed_s for r in all_runs
                                 if r.condition == condition),
        }
        for condition in ("full", "ablated")
    }
    ablated_failures = [
        {"candidate": r.candidate, "arm": r.arm, "error": r.error}
        for r in all_runs if r.condition == "ablated" and not r.ok
    ]

    included_targets = {
        target: values for target, values in per_target.items()
        if target not in contract_excluded_targets
    }
    no_sd = {
        target: values for target, values in included_targets.items()
        if values["observation_sd_proxy"] is None
    }
    no_sd_pass = all(
        values["p95_abs_relative_change"] is not None
        and values["p95_abs_relative_change"] <= 0.05
        for values in no_sd.values()
    )
    target_pass = (percentile(standardized, 50) < 0.10
                   and percentile(standardized, 95) < 0.25
                   and no_sd_pass)
    contrast_pass = all(
        item["passes_5pct"]
        for group in contrasts.values() for item in group.values()
    )
    tumour_pass = all(item["passes_5pct_p95"] for item in tumour.values())
    return {
        "readout_effects": {
            "n_standardized_comparisons": len(standardized),
            "median_abs_observation_sd": percentile(standardized, 50),
            "p95_abs_observation_sd": percentile(standardized, 95),
            "median_abs_relative_change": percentile(relative, 50),
            "p95_abs_relative_change": percentile(relative, 95),
            "targets_with_observation_sd": len(included_targets) - len(no_sd),
            "targets_without_observation_sd": sorted(no_sd),
            "contract_excluded_targets": sorted(contract_excluded_targets),
            "evaluation_excluded_targets": sorted(evaluation_excluded_targets),
            "unstandardized_targets_pass_5pct_relative_p95": no_sd_pass,
            "passes_contract": bool(target_pass),
            "per_target": per_target,
        },
        "arm_contrasts": contrasts,
        "tumour_trajectory": tumour,
        "solver": {
            "ablated_failures": ablated_failures,
            "passes_contract": not ablated_failures,
        },
        "runtime": runtime,
        "decision_contract": {
            "readouts": "median < 0.10 and p95 < 0.25 observation SD; targets "
                        "without reported spread require p95 relative change <= 5%",
            "arm_contrasts": "same sign and <= 5% central contrast change",
            "untreated_tumour": "p95 relative change <= 5% at day 90 and 365",
            "solver": "no new failures",
            "passes_all": bool(target_pass and contrast_pass and tumour_pass
                               and not ablated_failures),
        },
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parents[1]
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--model-root", type=Path,
                        default=Path(__import__("os").environ.get(
                            "MODEL_ROOT", root.parent / "pdac-build")))
    parser.add_argument("--prior", type=Path, required=True)
    parser.add_argument("--rows", type=Path, required=True)
    parser.add_argument("--readouts", type=Path, required=True)
    parser.add_argument("--cohorts", type=Path, default=root / "corpus/cohorts.yaml")
    parser.add_argument("--observables", type=Path,
                        default=root / "campaign/generated/observables.py")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--n", type=int, default=DEFAULT_N)
    parser.add_argument("--candidates", type=int, default=DEFAULT_CANDIDATES)
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    parser.add_argument("--timeout", type=float, default=300.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.model_root = args.model_root.resolve()
    args.binary = args.binary.resolve()
    theta, names = natural_patient_draws(args.prior, args.candidates)
    common = {
        "names": names, "binary": args.binary, "model_root": args.model_root,
        "timeout_s": args.timeout,
    }

    # Cheap first pass: diagnosis eligibility is shared by all arms.
    screen = run_jobs(({
        "candidate": i, "condition": "full", "arm": "baseline_no_treatment",
        "theta": theta[i], **common,
    } for i in range(args.candidates)), args.workers, "screen")
    baseline_ok = sorted(r.candidate for r in screen if r.ok)
    if len(baseline_ok) < args.n:
        raise SystemExit(
            f"only {len(baseline_ok)} of {args.candidates} candidates passed "
            f"baseline; need {args.n}. Increase --candidates.")

    # Allow headroom for the unlikely event that a treatment solve fails.
    provisional = baseline_ok[:min(len(baseline_ok), max(args.n + 32, args.n))]
    full_other = run_jobs(({
        "candidate": i, "condition": "full", "arm": arm, "theta": theta[i],
        **common,
    } for i in provisional for arm in ARMS if arm != "baseline_no_treatment"),
        args.workers, "full arms")
    full_by_key = {(r.candidate, r.arm): r for r in [*screen, *full_other]}
    accepted = [
        i for i in provisional
        if all(full_by_key[i, arm].ok for arm in ARMS)
    ][:args.n]
    if len(accepted) < args.n:
        raise SystemExit(
            f"only {len(accepted)} provisional candidates solved all arms; "
            "increase --candidates or the provisional headroom.")
    print(f"accepted cohort: {len(accepted)} candidates; indices {accepted[:5]} ... "
          f"{accepted[-5:]}", flush=True)

    ablated = run_jobs(({
        "candidate": i, "condition": "ablated", "arm": arm, "theta": theta[i],
        **common,
    } for i in accepted for arm in ARMS), args.workers, "C05 ablated")

    full_kept = [full_by_key[i, arm] for i in accepted for arm in ARMS]
    report = {
        "schema": "pdac-model-cut-ablation-v1",
        "cut_id": "C05",
        "mechanism": "CCL5/CCR5-specific Treg recruitment",
        "intervention": {ABLATION_PARAMETER: ABLATION_VALUE},
        "posterior_used": False,
        "design": {
            "kind": "between-patient prior draw at fixed elicited centre",
            "seed": SEED,
            "candidate_count": args.candidates,
            "accepted_count": len(accepted),
            "accepted_candidate_indices": accepted,
            "prior_path": str(args.prior),
            "prior_sha256": sha256(args.prior),
        },
        "model": {
            "root": str(args.model_root),
            "git_commit": __import__("subprocess").check_output(
                ["git", "-C", str(args.model_root), "rev-parse", "HEAD"],
                text=True).strip(),
            "binary": str(args.binary),
            "param_xml_sha256": sha256(
                args.model_root / "resources/cpp/param_all.xml"),
        },
        "inputs": {
            "rows_sha256": sha256(args.rows),
            "readouts_sha256": sha256(args.readouts),
            "cohorts_sha256": sha256(args.cohorts),
            "observables_sha256": sha256(args.observables),
        },
        "results": summarize(
            accepted=accepted, all_runs=[*full_kept, *ablated],
            rows_path=args.rows, readouts_path=args.readouts,
            cohorts_path=args.cohorts, observables_path=args.observables,
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"wrote {args.output}", flush=True)
    print(json.dumps(report["results"]["decision_contract"], indent=2), flush=True)


if __name__ == "__main__":
    main()
