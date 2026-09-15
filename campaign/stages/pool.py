"""Draw a patient design with Bayes-VPop and write the QSP pool format."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from campaign.artifacts import (read_meta, sha256_array, sha256_config, stage_dir,
                         write_meta)
from campaign.stages import prior as prior_stage

__all__ = ["run", "load_meta"]


def run(cfg: Config) -> Path:
    """Draw the pool and write it where stage 2 will find it."""
    import jax

    jax.config.update("jax_enable_x64", True)

    from bayes_vpop.pool import MU_SCALE, N_COMPONENTS, POOL_TAU_S, training_pool
    from campaign.pool_io import write_pool

    prior = prior_stage.load(cfg)
    pmeta = read_meta(cfg, "prior")
    n_design = int(cfg.pool["n_design"])
    n_score = int(cfg.pool["n_score"])

    theta, component = training_pool(
        prior.mu_0, prior.L_sigma_1, prior.omega_0, prior.L_R,
        logit=prior.logit, n_design=n_design, n_score=n_score,
        seed=int(cfg.pool["seed"]))
    names = list(prior.names)
    P = len(names)
    out = stage_dir(cfg, "pool")

    write_pool(out / "theta.csv", theta, names)

    meta = {
        # The DRAWN ROWS, not the prior they came from. The prior's fingerprint
        # does not move when n_design does, so a pool redrawn at twice the size
        # kept the same one -- and simulate, reduce and train all record
        # `stage:pool` and would have read `skip: current` against chunks for a
        # pool that no longer existed. Every array the right shape, every value
        # plausible, and the surrogate trained on half a design.
        "fingerprint": sha256_array(theta),
        "prior_fingerprint": pmeta["fingerprint"],
        # Every row to simulate, so stage 2 needs no special handling. The design
        # is rows [0, n_design) and the scoring block is the tail.
        "n_total": theta.shape[0],
        "n_design": n_design,
        "n_score": n_score,
        "score_draw": "iid from the same law; NOT a split of the design. Half of "
                      "it sits at component 0, the operating point.",
        "n_params": P,
        "seed": int(cfg.pool["seed"]),
        "sampler": "iid",
        "draw": f"patients: {N_COMPONENTS} centres, component 0 at (mu_0, 1), "
                f"then omega with R_bp around each",
        "n_components": N_COMPONENTS,
        "mu_scale": MU_SCALE,
        "pool_tau_s": POOL_TAU_S,
        # Which mixture component drew each row. The old meta carried
        # width_of_row instead; the component is the same statement and indexes
        # the scoring block's operating-point half, which is what gets read.
        "component": [int(c) for c in component],
        "mu_0": [float(m) for m in prior.mu_0],
        # Per coordinate, the sd of log theta over the whole drawn pool: the
        # hedge and the patient spread together, in the coordinate mu lives in.
        # The denominator of the distance a later stage measures mu against.
        "coverage_sd": [float(s) for s in np.log(theta).std(axis=0)],
        "omega_0_sha": pmeta["omega_0_sha"],
        # Beside the hash, because a hash cannot say WHICH WAY a width moved, and
        # the two directions are not the same risk. Widening puts the fit's cloud
        # outside the pool the surrogate learned, which is what the hash exists
        # to stop. Narrowing makes it a subset: the surrogate still interpolates,
        # and E_B measured on the wider cloud overstates its own error, so V
        # comes out inflated rather than flattered.
        "omega_0": [float(w) for w in prior.omega_0],
        "R_bp_sha": pmeta["R_bp_sha"],
        "n_logit": 0 if prior.logit is None else int(np.sum(prior.logit)),
        "param_names": names,
    }
    (out / "pool_meta.json").write_text(json.dumps(meta, indent=2))

    write_meta(cfg, "pool", {
        "fingerprint": sha256_array(theta),
        "reads": {"stage:prior": pmeta["fingerprint"],
                  "config:pool": sha256_config(cfg, "pool")},
        "n_total": theta.shape[0], "n_design": n_design, "n_score": n_score,
        "n_params": P,
    })
    radius = np.linalg.norm((np.log(theta) - prior.mu_0) / prior.omega_0, axis=1)
    print(f"pool           {theta.shape[0]} rows ({n_design} design + {n_score} "
          f"scoring), {P} parameters, {N_COMPONENTS} components")
    print(f"  radius       median {np.median(radius):.2f}, p10 "
          f"{np.percentile(radius, 10):.2f}, against sqrt(P) = {np.sqrt(P):.2f}")
    print(f"  -> {out}")
    return out


def load_meta(cfg: Config) -> dict:
    """``pool_meta.json``, which stages 3 and 4 need and which does NOT live
    beside the reduced parquets -- it sits next to ``theta.csv``. Getting that
    wrong is how a training run loses ``n_design`` and silently scores on a split
    of its own design instead of on the independent block."""
    read_meta(cfg, "pool")
    return json.loads((cfg.out / "pool" / "pool_meta.json").read_text())
