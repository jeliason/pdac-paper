"""Small, reproducible performance probes for the assembled campaign fit.

This is deliberately outside the campaign ladder: it writes no rung and cannot
be mistaken for a posterior fit.  The same command can run on a CPU or GPU and
records the device, configuration and repository revisions beside its result.

Examples::

    python -m campaign.benchmark gradient --config campaign/exploratory-diagnosed.yaml \
        --output artifacts/benchmarks/gradient-cpu.json

    python -m campaign.benchmark sampler --sampler walnuts --warmup 50 --samples 50 \
        --chains 2 --config campaign/exploratory-diagnosed.yaml \
        --output artifacts/benchmarks/walnuts
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import time
from pathlib import Path

import numpy as np

from campaign.config import load_config
from campaign.stages import fit as fit_stage


def _revision(path: Path) -> str:
    return subprocess.run(
        ["git", "-C", str(path), "rev-parse", "HEAD"],
        check=True, capture_output=True, text=True).stdout.strip()


def _context(cfg, config_path: Path, ndim: int, rows: int) -> dict:
    import jax
    import vpop
    from vpop.ladder import read_meta, sha256_config

    return {
        "config": str(config_path.resolve()),
        "pdac_revision": _revision(cfg.root),
        "vpop_revision": _revision(Path(vpop.__file__).resolve().parents[2]),
        "fit_config_fingerprint": sha256_config(cfg, "fit"),
        "problem_fingerprint": read_meta(cfg, "problem")["fingerprint"],
        "basis_fingerprint": read_meta(cfg, "basis")["fingerprint"],
        "python": platform.python_version(),
        "hostname": platform.node(),
        "jax": jax.__version__,
        "backend": jax.default_backend(),
        "devices": [str(d) for d in jax.devices()],
        "jax_enable_x64": bool(jax.config.read("jax_enable_x64")),
        "cpu_count": os.cpu_count(),
        "slurm": {key: os.environ.get(key) for key in (
            "SLURM_JOB_ID", "SLURM_JOB_PARTITION", "SLURM_JOB_ACCOUNT",
            "SLURM_CPUS_PER_TASK", "SLURM_JOB_GPUS")},
        "n_cloud": int(cfg.fit["n_cloud"]),
        "ndim": int(ndim),
        "rows": int(rows),
    }


def _write(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps(payload, indent=2))
    print(f"  -> {path}")


def gradient(args) -> None:
    from vpop.sample import flat_model

    if args.repeats < 1:
        raise SystemExit("--repeats must be positive")
    cfg = load_config(args.config)
    spec, problem, V_chol, observed, _labels, _parts = fit_stage.build(cfg)
    flat = flat_model(spec, problem, V_chol, observed)
    rows = sum(len(y) for y in observed)

    t0 = time.perf_counter()
    value, grad = flat.logdensity_and_grad(flat.initial)
    compile_seconds = time.perf_counter() - t0
    times = []
    for _ in range(args.repeats):
        t0 = time.perf_counter()
        value, grad = flat.logdensity_and_grad(flat.initial)
        times.append(time.perf_counter() - t0)

    payload = {
        "kind": "gradient",
        **_context(cfg, args.config, flat.ndim, rows),
        "repeats": int(args.repeats),
        "compile_seconds": compile_seconds,
        "gradient_ms": [1000.0 * t for t in times],
        "gradient_ms_median": 1000.0 * float(np.median(times)),
        "logdensity": float(value),
        "gradient_norm": float(np.linalg.norm(grad)),
    }
    _write(Path(args.output), payload)


def metric(args) -> None:
    """Time the real Gauss--Newton build without replacing its fit artifact."""
    from vpop.metric import laplace_inverse_mass
    from vpop.model.fit import site_spec

    cfg = load_config(args.config)
    spec, problem, V_chol, observed, _labels, _parts = fit_stage.build(cfg)
    rows = sum(len(y) for y in observed)
    ndim = sum(max(int(np.size(value)), 1)
               for _, value, _ in site_spec(spec))

    t0 = time.perf_counter()
    (dense,) = laplace_inverse_mass(spec, problem, V_chol).values()
    dense = np.asarray(dense)
    wall = time.perf_counter() - t0
    eigenvalues = np.linalg.eigvalsh(dense)
    payload = {
        "kind": "metric",
        **_context(cfg, args.config, ndim, rows),
        "wall_seconds": wall,
        "shape": list(dense.shape),
        "condition": float(eigenvalues.max() / eigenvalues.min()),
    }
    if args.reference is not None:
        with np.load(args.reference) as saved:
            reference = np.asarray(saved["inv_metric"])
        if reference.shape != dense.shape:
            raise SystemExit(
                f"--reference is {reference.shape}, candidate is {dense.shape}")
        delta = dense - reference
        payload.update({
            "reference": str(args.reference.resolve()),
            "reference_max_abs_error": float(np.abs(delta).max()),
            "reference_relative_frobenius_error": float(
                np.linalg.norm(delta) / np.linalg.norm(reference)),
        })
    _write(Path(args.output), payload)


def combine(args) -> None:
    """Replay the combine phases without replacing the campaign posterior."""
    timings = {}
    t0 = time.perf_counter()
    import arviz as az

    from vpop.checks import posterior_movement
    from vpop.inference import concat_chains
    from vpop.model.fit import site_spec
    timings["imports_seconds"] = time.perf_counter() - t0

    cfg = load_config(args.config)
    t0 = time.perf_counter()
    spec, _problem, _V_chol, observed, _labels, parts = fit_stage.build(cfg)
    timings["build_seconds"] = time.perf_counter() - t0

    chains = int(cfg.fit["chains"])
    paths = [cfg.out / "fit" / f"chain_{chain}.nc"
             for chain in range(chains)]
    absent = [str(path) for path in paths if not path.exists()]
    if absent:
        raise SystemExit(f"combine benchmark lacks chains: {absent}")
    t0 = time.perf_counter()
    idata = concat_chains(paths)
    timings["concat_seconds"] = time.perf_counter() - t0

    output = Path(args.output)
    draws_path = output.with_suffix(".nc")
    draws_path.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    idata.to_netcdf(draws_path)
    timings["write_seconds"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    movement = posterior_movement(
        spec, idata, centre_directions=parts["B"],
        width_directions=parts["B_u"], labels=parts["names"],
        seed=int(cfg.fit["seed"]))
    timings["movement_seconds"] = time.perf_counter() - t0

    sites = [name for name, _, _ in site_spec(spec)
             if name in idata.posterior]
    t0 = time.perf_counter()
    summary = az.summary(idata, var_names=sites)
    timings["summary_seconds"] = time.perf_counter() - t0
    payload = {
        "kind": "combine",
        **_context(cfg, args.config,
                   sum(max(int(np.size(value)), 1)
                       for _, value, _ in site_spec(spec)),
                   sum(len(y) for y in observed)),
        "chains": chains,
        "draws": int(idata.posterior.sizes["draw"]),
        "timings": timings,
        "timed_seconds": float(sum(timings.values())),
        "r_hat_max": float(summary["r_hat"].max()),
        "ess_bulk_min": float(summary["ess_bulk"].min()),
        "movement_groups": {name: len(values) for name, values in movement.items()
                            if isinstance(values, dict)},
        "replay_draws": str(draws_path),
    }
    _write(output, payload)


def sampler(args) -> None:
    import arviz as az

    from vpop.model.fit import site_spec
    from vpop.samplers import nuts, walnuts

    if args.chains < 2:
        raise SystemExit("--chains must be at least 2 so R-hat is defined")
    if args.warmup < 1 or args.samples < 1:
        raise SystemExit("--warmup and --samples must be positive")
    cfg = load_config(args.config)
    spec, problem, V_chol, observed, labels, parts = fit_stage.build(cfg)
    rows = sum(len(y) for y in observed)
    common = dict(
        chains=args.chains, warmup=args.warmup, samples=args.samples,
        seed=args.seed, labels=labels,
        V0_chol=parts["cov"].chol_untruncated)

    t0 = time.perf_counter()
    if args.sampler == "nuts":
        idata = nuts(
            spec, problem, V_chol, observed,
            max_tree_depth=int(cfg.fit["max_doublings"]), **common)
    else:
        idata = walnuts(
            spec, problem, V_chol, observed,
            max_doublings=int(cfg.fit["max_doublings"]),
            jitter=0.0, early_stop=False, **common)
    wall = time.perf_counter() - t0

    sites = [name for name, _, _ in site_spec(spec)
             if name in idata.posterior]
    summary = az.summary(idata, var_names=sites)
    root = Path(args.output)
    root.parent.mkdir(parents=True, exist_ok=True)
    draws_path = root.with_suffix(".nc")
    idata.to_netcdf(draws_path)

    payload = {
        "kind": "sampler",
        **_context(cfg, args.config,
                   sum(max(int(np.size(v)), 1)
                       for _, v, _ in site_spec(spec)), rows),
        "sampler": args.sampler,
        "chains": int(args.chains),
        "warmup": int(args.warmup),
        "samples": int(args.samples),
        "seed": int(args.seed),
        "wall_seconds": wall,
        "ess_bulk_min": float(summary["ess_bulk"].min()),
        "ess_bulk_median": float(summary["ess_bulk"].median()),
        "ess_bulk_per_second_median": float(summary["ess_bulk"].median() / wall),
        "r_hat_max": float(summary["r_hat"].max()),
        "draws": str(draws_path),
    }
    if "diverging" in idata.sample_stats:
        payload["divergences"] = int(np.asarray(
            idata.sample_stats["diverging"]).sum())
    if "n_steps" in idata.sample_stats:
        steps = np.asarray(idata.sample_stats["n_steps"])
        payload["leapfrog_steps_median"] = float(np.median(steps))
        payload["leapfrog_steps_total"] = int(steps.sum())
    _write(root.with_suffix(".json"), payload)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    g = sub.add_parser("gradient", help="compile once and time steady gradients")
    g.add_argument("--config", type=Path, required=True)
    g.add_argument("--repeats", type=int, default=10)
    g.add_argument("--output", type=Path, required=True)
    g.set_defaults(run=gradient)

    m = sub.add_parser("metric", help="time the full metric without replacing it")
    m.add_argument("--config", type=Path, required=True)
    m.add_argument("--reference", type=Path)
    m.add_argument("--output", type=Path, required=True)
    m.set_defaults(run=metric)

    c = sub.add_parser("combine", help="time a non-destructive combine replay")
    c.add_argument("--config", type=Path, required=True)
    c.add_argument("--output", type=Path, required=True)
    c.set_defaults(run=combine)

    s = sub.add_parser("sampler", help="run a short matched sampler probe")
    s.add_argument("--config", type=Path, required=True)
    s.add_argument("--sampler", choices=("nuts", "walnuts"), required=True)
    s.add_argument("--chains", type=int, default=2)
    s.add_argument("--warmup", type=int, default=50)
    s.add_argument("--samples", type=int, default=50)
    s.add_argument("--seed", type=int, default=20260824)
    s.add_argument("--output", type=Path, required=True)
    s.set_defaults(run=sampler)

    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
