"""Stage 9. The posterior. eq:post, as ArviZ ``InferenceData``.

The expensive rung, and the only one that samples. Everything it needs was
frozen by the three before it: :mod:`campaign.stages.problem` holds ``V``'s
addends and ``T-hat``, :mod:`campaign.stages.basis` holds the span, and
:mod:`campaign.stages.mechanism` rebuilds the forward map.

**``V`` is re-assembled here, and this is the one place it gains
``truncation_V``.** A reduced fit samples ``mu_c`` and holds the span's
complement at ``mu_0``. That complement was not learned, it was declared
unmeasured, so its prior variance belongs in ``V`` -- otherwise the rows pull as
though those directions were known exactly, and the fit reports the intervals of
a model that measured every population coordinate from a sparse summary corpus.
Stage 7 kept ``V^boot``,
``E_B`` and ``eta`` as separate addends precisely so this could be added without
re-bootstrapping, and re-ridging an already-ridged ``V`` is not the same
operation.

**The population target decides the sampler.** A source-population fit applies
the surrogate's eligibility weights and therefore uses WALNUTS: on that gated
geometry numpyro's step size collapsed about 5000x and its trajectories pinned
at the depth cap. A diagnosed-population fit explicitly replaces those weights
with uniform cohort weights and uses standard numpyro NUTS, which is faster and
also supplies divergences and energy diagnostics. Both use the dense Laplace
covariance ``G^-1`` computed from this fit's own truncation-augmented ``V``;
numpyro receives it in its unconstrained coordinates and sorted site order.

**Nothing here gates on convergence.** The run prints R-hat and ESS because a
twelve-hour job should say what happened, and stops there: whether a fit is good
enough is a reading of the whole posterior against the corpus, not a threshold
this stage is entitled to apply.
"""
from __future__ import annotations

import json
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from campaign.config import Config
from vpop.ladder import (Barrier, config_dep, read_meta, sha256_config, stage_dir,
                         sha256_file, write_meta)

__all__ = ["build", "load", "run", "fit_one", "build_metric"]


def _validate_population_target(cfg: Config, problem) -> None:
    """Refuse a diagnosed sampler over a problem that restored screening."""
    if cfg.population_target != "diagnosed":
        return
    screens = problem.screens
    expected = set(problem.specs_by_cohort)
    if (screens is None or set(screens) != expected
            or any(value is not None for value in screens.values())):
        raise SystemExit(
            "the campaign declares a diagnosed population but the reloaded "
            "Problem does not explicitly disable screening for every cohort. "
            "Refusing to select numpyro for a gated likelihood.")


def build(cfg: Config):
    """``(spec, problem, V_chol, observed, labels, parts)``: everything to sample.

    Split from :func:`run` so the assembled problem can be inspected, or handed
    to a different sampler, without starting a chain.
    """
    import jax.numpy as jnp

    from campaign.stages import basis as basis_stage
    from campaign.stages import problem as problem_stage
    from vpop.emit import Labels
    from vpop.model.basis import truncation_blocks
    from vpop.model.blocks import assemble_V

    problem, _cov, observed, parts = problem_stage.load(cfg)
    _validate_population_target(cfg, problem)
    centre_basis, width_basis, held = basis_stage.load(cfg)
    B, B_u = centre_basis.B, width_basis.B
    sizes = [len(o) for o in observed]

    # The prior variance of the directions each span drops, in the rows' own
    # units. `held` is excluded: a coordinate the corpus is not entitled to infer
    # is ASSERTED at mu_0, not dropped for economy, and inflating V for it would
    # say the fit is uncertain about a number the model states.
    #
    # Both blocks pay it. The widths were reduced too as of the u basis, and a
    # reduction whose dropped directions do not reach V reports the intervals of
    # a model that knows them exactly -- the same error for omega as for mu. The
    # two complements are independent priors, so their contributions to tau's
    # covariance add.
    #
    # `truncation_blocks` rather than this stage's own arithmetic. Until
    # 2026-08-19 the width term was built here by augmenting B_u with the
    # centring direction, which is the right matrix and was the package path's
    # equal only by coincidence: the two implementations were not the same code,
    # and the package's was scaling tau_u twice. One call now prices both blocks,
    # from the Basis objects that carry their own held set and their own site, so
    # the campaign and the package cannot disagree again.
    trunc = truncation_blocks(sizes, centre=centre_basis, widths=width_basis)
    cov = assemble_V(problem.plans, parts["v_boot"], parts["E"],
                     eta=parts["eta"], trunc=trunc)

    spec = problem_stage.fit_spec(cfg, parts, mu_basis=B, u_basis=B_u,
                                  held=tuple(held))
    names = list(parts["prior"].names)
    design = parts["design"]
    labels = Labels(param=names, z_a=list(design.columns),
                    z_b=list(design.columns), aux=list(parts["aux"]))

    return (spec, problem, [jnp.asarray(L) for L in cov.chol],
            [jnp.asarray(o) for o in observed], labels,
            {**parts, "cov": cov, "trunc": trunc,
             "trunc_mu": truncation_blocks(sizes, centre=centre_basis),
             "trunc_u": truncation_blocks(sizes, widths=width_basis),
             "B": B, "B_u": B_u, "held": held, "names": names})


def _fit_command(cfg: Config, chains: int, absent: list[int]) -> str:
    """What to submit, with this campaign's own numbers filled in."""
    if cfg.population_target == "diagnosed":
        return (
            f"{len(absent)} of {chains} chains have no draws yet: {absent}.\n\n"
            "  m=$(sbatch --parsable campaign/sbatch/fit_metric.sbatch)\n"
            f"  jid=$(sbatch --parsable --dependency=afterok:$m \\\n"
            f"          --array=0-{chains - 1} \\\n"
            "          campaign/sbatch/fit_chains.sbatch)\n"
            "  STAGE=fit ... sbatch --dependency=afterok:$jid --mem=16G \\\n"
            "      campaign/sbatch/climb.sbatch\n\n"
            "The diagnosed-population likelihood is unweighted and uses "
            "numpyro NUTS. The first job computes the dense Laplace G^-1 once "
            "from the fit's truncation-augmented V; every chain reads that same "
            "matrix, and the short exploratory warmup freezes it rather than "
            "estimating a replacement metric.")
    return (
        f"{len(absent)} of {chains} chains have no draws yet: {absent}.\n\n"
        f"  m=$(sbatch --parsable --time=00:30:00 --mem=16G --wrap=\"...\\\n"
        f"        -m campaign.stages.fit --metric\")\n"
        f"  sbatch --dependency=afterok:$m --array=0-{chains - 1} \\\n"
        f"      campaign/sbatch/fit_chains.sbatch\n\n"
        "The metric is built once and shared: G = prior precision + J' V^-1 J\n"
        "is a deterministic function of the plug-in, so four tasks computing it\n"
        "pay four Jacobians for one identical answer.\n\n"
        "One task per chain. Chains are independent by construction -- that is\n"
        "what makes R-hat a comparison between them -- so running four inside\n"
        "one process bought nothing but a fourfold tape: it is why the 24G\n"
        "default OOM-killed a fit that fits comfortably per chain.\n\n"
        "Then climb again to combine them and read convergence. slurm will\n"
        "chain the two:\n\n"
        f"  jid=$(sbatch --parsable --array=0-{chains - 1} \\\n"
        "          campaign/sbatch/fit_chains.sbatch)\n"
        "  STAGE=fit ... sbatch --dependency=afterok:$jid --mem=16G \\\n"
        "      campaign/sbatch/climb.sbatch\n\n"
        "R-hat is computed HERE and never in a task: a chain cannot say whether\n"
        "it agrees with the others, which is the whole of what convergence is."
    )


def _metric_provenance(cfg: Config, spec) -> dict:
    """Inputs and coordinate layout that make a saved metric reusable."""
    from vpop.model.fit import site_spec

    return {
        "version": 1,
        "sites": [
            {"name": name, "shape": list(np.shape(value))}
            for name, value, _ in site_spec(spec)
        ],
        "reads": {
            "stage:problem": read_meta(cfg, "problem")["fingerprint"],
            "stage:basis": read_meta(cfg, "basis")["fingerprint"],
            "config:prior": sha256_config(cfg, "prior"),
        },
    }


def _load_metric(cfg: Config, spec, path: Path) -> np.ndarray:
    """Load a shared metric only when it belongs to this exact fit."""
    if not path.exists():
        raise SystemExit(
            f"no {path}. Split chains share one deterministic metric rather "
            "than compiling its Jacobian independently. Build it first:\n\n"
            "  sbatch campaign/sbatch/fit_metric.sbatch")
    with np.load(path) as z:
        inv = np.asarray(z["inv_metric"])
        if "provenance" not in z:
            raise SystemExit(
                f"{path} predates metric provenance. Rebuild it before "
                "sampling so its problem, basis, prior and site order can "
                "be verified.")
        actual = json.loads(str(z["provenance"].item()))
    expected = _metric_provenance(cfg, spec)
    if actual != expected:
        raise SystemExit(
            f"{path} was built for different fit inputs or coordinates. "
            "Rebuild it before sampling.")
    return inv


def _setup_statistics(parts, observed) -> dict:
    """Small fit facts needed both when sampling and when combining."""
    inflate = np.concatenate([
        np.sqrt(np.diag(np.asarray(t))
                / np.maximum(np.diag(np.asarray(v)), 1e-300))
        for t, v in zip(parts["trunc"], parts["cov"].V)])
    share = [sum(float(np.diag(np.asarray(block)).sum()) for block in term)
             for term in (parts["trunc_mu"], parts["trunc_u"])]
    return {
        "rows": sum(len(o) for o in observed),
        "basis_rank": int(np.asarray(parts["B"]).shape[1]),
        "u_basis_rank": int(np.asarray(parts["B_u"]).shape[1]),
        "n_params": len(parts["names"]),
        "truncation_median": float(np.median(inflate)),
        "truncation_p90": float(np.percentile(inflate, 90)),
        "truncation_centre_share": float(
            share[0] / max(sum(share), 1e-300)),
    }


def _combine_context(cfg: Config, spec, observed, parts) -> dict:
    """Serializable post-processing inputs saved with the shared metric."""
    from vpop.model.fit import site_spec

    setup = _setup_statistics(parts, observed)
    metadata = {
        "version": 1,
        "reads": _metric_provenance(cfg, spec)["reads"],
        "fit_config": sha256_config(cfg, "fit"),
        "sites": [name for name, _, _ in site_spec(spec)],
        "names": [str(name) for name in parts["names"]],
        "fix_omega": [int(j) for j in spec.fix_omega],
        "mu_held": [int(j) for j in spec.mu_held],
        "u_held": [int(j) for j in spec.u_held],
        "tau_s": float(spec.tau_s),
        "tau_u": float(spec.tau_u),
        "has_mu_basis": spec.mu_basis is not None,
        "has_u_basis": spec.u_basis is not None,
        **setup,
    }
    return {
        "combine_context": json.dumps(metadata, sort_keys=True),
        "combine_mu_0": np.asarray(spec.mu_0),
        "combine_L_sigma_1": np.asarray(spec.L_sigma_1),
        "combine_omega_0": np.asarray(spec.omega_0),
        "combine_mu_basis": (np.asarray(spec.mu_basis)
                             if spec.mu_basis is not None
                             else np.empty((spec.n_params, 0))),
        "combine_u_basis": (np.asarray(spec.u_basis)
                            if spec.u_basis is not None
                            else np.empty((spec.n_params, 0))),
    }


def _load_combine_context(cfg: Config, path: Path) -> dict | None:
    """Load the light post-processing view; old metric files fall back safely."""
    with np.load(path) as saved:
        if "combine_context" not in saved:
            return None
        metadata = json.loads(str(saved["combine_context"].item()))
        arrays = {name: np.asarray(saved[name]) for name in (
            "combine_mu_0", "combine_L_sigma_1", "combine_omega_0",
            "combine_mu_basis", "combine_u_basis")}
    expected_reads = {
        "stage:problem": read_meta(cfg, "problem")["fingerprint"],
        "stage:basis": read_meta(cfg, "basis")["fingerprint"],
        "config:prior": sha256_config(cfg, "prior"),
    }
    if (metadata.get("version") != 1
            or metadata.get("reads") != expected_reads
            or metadata.get("fit_config") != sha256_config(cfg, "fit")):
        raise SystemExit(
            f"{path} carries post-processing inputs for a different fit. "
            "Rebuild the shared metric before combining its chains.")
    prior = SimpleNamespace(
        n_params=int(metadata["n_params"]),
        mu_0=arrays["combine_mu_0"],
        L_sigma_1=arrays["combine_L_sigma_1"],
        omega_0=arrays["combine_omega_0"],
        tau_s=float(metadata["tau_s"]), tau_u=float(metadata["tau_u"]),
        fix_omega=tuple(metadata["fix_omega"]),
        mu_held=tuple(metadata["mu_held"]),
        u_held=tuple(metadata["u_held"]),
        mu_basis=(arrays["combine_mu_basis"]
                  if metadata["has_mu_basis"] else None),
        u_basis=(arrays["combine_u_basis"]
                 if metadata["has_u_basis"] else None),
    )
    return {**metadata, "prior": prior,
            "B": arrays["combine_mu_basis"],
            "B_u": arrays["combine_u_basis"]}


def build_metric(cfg: Config) -> Path:
    """The Gauss-Newton metric, ONCE, for every chain to share.

    ``G = prior precision + J' V^-1 J`` at the plug-in, linearised at the prior
    where ``V`` was frozen. It is a deterministic function of that plug-in, so
    the four chain tasks would otherwise compute four identical answers and pay
    four Jacobians for one -- and a Jacobian over this corpus is the same couple
    of minutes stage 8 spends.

    Computed against the fit's OWN V, truncation included. Stage 8's is V
    without it, deliberately, since whitening the sensitivity by a matrix that
    already holds the term being determined would be circular -- so the metric
    cannot be lifted from there.
    """
    from vpop.metric import laplace_inverse_mass

    spec, problem, V_chol, observed, _labels, parts = build(cfg)
    out = stage_dir(cfg, "fit")
    (dense,) = laplace_inverse_mass(spec, problem, V_chol).values()
    # DENSE, not its diagonal. walnutpie takes only a diagonal metric, so vpop
    # applies this one as a change of variables instead; np.diag here kept the
    # scales and discarded the correlations among the directions the corpus
    # informs, which is where mu_c's mixing was going.
    inv = np.asarray(dense)
    path = out / "metric.npz"
    provenance = _metric_provenance(cfg, spec)
    np.savez(path, inv_metric=inv,
             provenance=json.dumps(provenance, sort_keys=True),
             **_combine_context(cfg, spec, observed, parts))
    ev = np.linalg.eigvalsh(inv)
    print(f"metric         Gauss-Newton dense, {inv.shape[0]} coordinates, "
          f"condition {ev.max() / max(ev.min(), 1e-300):.3g}")
    off = inv - np.diag(np.diag(inv))
    scale = np.sqrt(np.outer(np.diag(inv), np.diag(inv)))
    print(f"  correlation  max |off-diagonal| {np.abs(off / scale).max():.3f}, "
          f"median {np.median(np.abs(off / scale)):.3f} -- what np.diag dropped")
    print(f"  -> {path}")
    return path


def fit_one(cfg: Config, chain: int) -> Path:
    """Sample ONE chain and write its draws. The unit of work and of a task.

    Its seed is the config's plus the chain index, so a chain re-run alone
    reproduces itself rather than the whole set.
    """
    from vpop.samplers import nuts, walnuts

    spec, problem, V_chol, observed, labels, parts = build(cfg)
    out = stage_dir(cfg, "fit")
    _report_setup(cfg, parts, observed)
    diagnosed = cfg.population_target == "diagnosed"
    metric = out / "metric.npz"
    inv = _load_metric(cfg, spec, metric)
    if diagnosed:
        from vpop.metric import adaptation_window, should_fix_mass
        from vpop.model.fit import site_spec

        dim = sum(max(int(np.size(value)), 1)
                  for _, value, _ in site_spec(spec))
        fixed = should_fix_mass(dim, int(cfg.fit["warmup"]))
        print(f"  chain {chain}      seed {int(cfg.fit['seed']) + chain}, "
              f"numpyro NUTS, dense Laplace G^-1 in unconstrained sorted-site "
              f"coordinates; adaptation window "
              f"{adaptation_window(int(cfg.fit['warmup']))} for {dim} "
              f"coordinates ({'frozen' if fixed else 'warmup-adapted'})")
    else:
        # WHICH metric, not just that one was shared: a (n, n) array is applied
        # as a change of variables and a (n,) one is a diagonal metric.
        kind = "dense, as a change of variables" if inv.ndim == 2 else "diagonal"
        print(f"  chain {chain}      seed {int(cfg.fit['seed']) + chain}, "
              f"jitter {cfg.fit['jitter']}, WALNUTS shared metric ({kind})")

    t0 = time.time()
    common = dict(
        chains=1, warmup=int(cfg.fit["warmup"]),
        samples=int(cfg.fit["samples"]), seed=int(cfg.fit["seed"]) + chain,
        labels=labels)
    if diagnosed:
        idata = nuts(
            spec, problem, V_chol, observed,
            max_tree_depth=int(cfg.fit["max_doublings"]),
            inv_metric=inv,
            # eq:mucond uses V before truncation for the restored complement.
            V0_chol=parts["cov"].chol_untruncated, **common)
    else:
        idata = walnuts(
            spec, problem, V_chol, observed,
            max_doublings=int(cfg.fit["max_doublings"]),
            jitter=float(cfg.fit["jitter"]), inv_metric=inv,
            V0_chol=parts["cov"].chol_untruncated, **common)
    wall = time.time() - t0
    path = out / f"chain_{chain}.nc"
    idata.to_netcdf(path)
    print(f"  -> {path}  ({wall / 60:.1f} min)")
    return path


def _report_setup(cfg: Config, parts, observed) -> float:
    """What the fit is sampling and what the reduction costs. Returns the
    median ``sqrt(trunc/V)``, which is that cost as one number."""
    stats = _setup_statistics(parts, observed)
    _report_setup_statistics(cfg, stats)
    return stats["truncation_median"]


def _report_setup_statistics(cfg: Config, stats: dict) -> None:
    """Print the same setup report from either a full build or its saved view."""
    print(f"fit            {stats['rows']} rows, {stats['basis_rank']} centre and "
          f"{stats['u_basis_rank']} width directions of {stats['n_params']} "
          "parameters")
    print(f"  truncation   sqrt(trunc/V) per row: median "
          f"{stats['truncation_median']:.3f}, p90 "
          f"{stats['truncation_p90']:.3f}  "
          f"({stats['truncation_centre_share']:.0%} centre, "
          f"{1.0 - stats['truncation_centre_share']:.0%} width)")
    sampler = "numpyro NUTS" if cfg.population_target == "diagnosed" else "WALNUTS"
    print(f"  sampler      {sampler}, {cfg.fit['chains']} chains, "
          f"{cfg.fit['warmup']} warmup + {cfg.fit['samples']} draws")


def run(cfg: Config) -> Path:
    """Combine the chains, read convergence across them, and write the posterior."""
    combine_started = time.time()
    import arviz as az

    from vpop.inference import concat_chains

    out = stage_dir(cfg, "fit")
    chains = int(cfg.fit["chains"])
    absent = [c for c in range(chains) if not (out / f"chain_{c}.nc").exists()]
    if absent:
        raise Barrier(_fit_command(cfg, chains, absent))

    context = _load_combine_context(cfg, out / "metric.npz")
    if context is None:
        # Metrics built before the post-processing view was added remain valid;
        # they simply pay the old full reconstruction once when combined.
        from vpop.model.fit import site_spec

        spec, _problem, _V_chol, observed, _labels, parts = build(cfg)
        truncation_median = _report_setup(cfg, parts, observed)
        k = int(np.asarray(parts["B"]).shape[1])
        rows = sum(len(o) for o in observed)
        sites = [n for n, _, _ in site_spec(spec)]
        movement_prior = spec
        centre_directions, width_directions = parts["B"], parts["B_u"]
        names = parts["names"]
        held = parts["held"]
    else:
        _report_setup_statistics(cfg, context)
        truncation_median = float(context["truncation_median"])
        k, rows = int(context["basis_rank"]), int(context["rows"])
        sites = context["sites"]
        movement_prior = context["prior"]
        centre_directions, width_directions = context["B"], context["B_u"]
        names = context["names"]
        held = context["mu_held"]

    # Concatenated along `chain`, which is what makes the R-hat below a
    # comparison BETWEEN chains rather than a statement about one.
    t0 = time.time()
    idata = concat_chains([out / f"chain_{c}.nc" for c in range(chains)])
    concat_seconds = time.time() - t0
    idata.to_netcdf(out / "posterior.nc")

    # eq:moved.  Eigenvector movement lives in the standardized latent
    # coordinates the bases were built in; named-parameter movement lives on
    # the physical mu_j and log omega_j marginals.  Combining those as one set
    # of axes is wrong whenever L_sigma_1 is correlated.  The complete profile
    # is an artifact rather than a few selected values printed after inspection.
    from vpop.checks import posterior_movement

    movement = posterior_movement(
        movement_prior, idata, centre_directions=centre_directions,
        width_directions=width_directions, labels=names,
        seed=int(cfg.fit["seed"]))
    (out / "movement.json").write_text(json.dumps(movement, indent=2))

    def movement_summary(group):
        values = movement[group]
        w = np.array([v["wasserstein_1"] for v in values.values()])
        return {"n": len(w), "max_w1": float(w.max()) if len(w) else None,
                "n_w1_at_least_0_1": int((w >= 0.1).sum())}

    moved = {group: movement_summary(group) for group in
             ("centre_directions", "width_directions",
              "centre_marginals", "width_marginals")}

    # The run saying what happened, not a gate; see the module docstring.
    #
    # On the SAMPLED sites, which for a reduced fit means mu_c and not mu. Two
    # reasons and both matter. `mu` holds the basis's complement at zero, so
    # along every dropped direction it is a constant and R-hat is meaningless
    # there; `mu_pop` restores the complement from a FRESH normal draw per
    # sample, so its between-chain variance is mostly that draw and it would
    # report near-perfect mixing whatever the chains did. Convergence is a
    # property of the sampler's own coordinates.
    sites = [name for name in sites if name in idata.posterior]
    summary = az.summary(idata, var_names=sites)
    r_hat, ess = summary["r_hat"], summary["ess_bulk"]
    worst = r_hat.idxmax()

    write_meta(cfg, "fit", {
        "fingerprint": sha256_file(out / "posterior.nc")[:16],
        "reads": {"stage:problem": read_meta(cfg, "problem")["fingerprint"],
                  "stage:basis": read_meta(cfg, "basis")["fingerprint"],
                  # The sampler half, which is all this rung adds over basis.
                  **config_dep(cfg, "fit", ("chains", "warmup", "samples",
                                            "seed", "max_doublings",
                                            "jitter")),
                  "config:prior": sha256_config(cfg, "prior")},
        # The chains ran as separate jobs, so their wall clocks are in their
        # own logs; this is the combine.
        "sampler": ("nuts" if cfg.population_target == "diagnosed"
                    else "walnuts"),
        "combine_seconds": round(time.time() - combine_started, 1),
        "concat_seconds": round(concat_seconds, 1),
        "chains": int(idata.posterior.sizes["chain"]),
        "draws": int(idata.posterior.sizes["draw"]),
        "basis_rank": k, "n_rows": rows,
        "r_hat_max": float(r_hat.max()), "r_hat_max_at": str(worst),
        "ess_bulk_min": float(ess.min()), "ess_bulk_min_at": str(ess.idxmin()),
        "n_above_r_hat_1_01": int((r_hat > 1.01).sum()),
        "truncation_median": truncation_median,
        "step_size": [float(s) for s in
                      np.asarray(idata.sample_stats["step_size"])[:, 0]],
        "hold": [names[j] for j in held],
        "movement": moved,
        **({"divergences": int(np.asarray(
                idata.sample_stats["diverging"]).sum())}
           if "diverging" in idata.sample_stats else {}),
    })

    print(f"  R-hat        max {r_hat.max():.4f} ({worst}), "
          f"{int((r_hat > 1.01).sum())} of {len(r_hat)} above 1.01")
    print(f"  ESS bulk     min {ess.min():.0f} ({ess.idxmin()})")
    if "diverging" in idata.sample_stats:
        print(f"  divergences  "
              f"{int(np.asarray(idata.sample_stats['diverging']).sum())}")
    print("  step size    " + ", ".join(
        f"{s:.3g}" for s in np.asarray(idata.sample_stats["step_size"])[:, 0]))
    print("  movement     " + ", ".join(
        f"{g} {r['n_w1_at_least_0_1']}/{r['n']} >= 0.1"
        for g, r in moved.items()))
    print(f"  -> {out / 'posterior.nc'}")
    return out


def load(cfg: Config):
    """The posterior. ``arviz.from_netcdf`` on the frozen file."""
    import arviz as az

    read_meta(cfg, "fit")
    return az.from_netcdf(cfg.out / "fit" / "posterior.nc")


def main(argv=None) -> int:
    """``python -m campaign.stages.fit --chain <i>``, one array task.

    ``--chain`` and nothing else: the seed is the config's plus the index, so
    two tasks cannot be given the same one. Four chains at one seed look like
    four chains and are one chain four times.
    """
    import argparse

    from campaign.config import load_config

    ap = argparse.ArgumentParser(description=main.__doc__)
    ap.add_argument("--config", type=Path,
                    default=Path(__file__).resolve().parents[1] / "campaign.yaml")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--chain", type=int, help="SLURM_ARRAY_TASK_ID")
    g.add_argument("--metric", action="store_true",
                   help="build the shared metric the chains read")
    args = ap.parse_args(argv)

    cfg = load_config(args.config)
    if args.metric:
        build_metric(cfg)
        return 0
    chains = int(cfg.fit["chains"])
    if not 0 <= args.chain < chains:
        raise SystemExit(
            f"--chain {args.chain} against {chains} chains in campaign.yaml. "
            f"The array must be --array=0-{chains - 1}.")
    fit_one(cfg, args.chain)
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main())
