"""Stage 6. eq:crn through eq:readout, assembled and checked.

Three objects, from three earlier stages, and vpop keeps them apart on purpose:

``Population``   eq:crn. The between-patient copula and the frozen common random
                 numbers. From stage 0.
``Surrogate``    parameters to readouts, plus eq:elig's status head. From stage 4,
                 with ``h_r`` from :mod:`readouts` -- the one piece vpop expects a
                 model to bring.
``Measurement``  eq:disc. The predeclared reference-coded measurement-context
                 design and which readout each target reads. From stage 5.

This stage writes no array. It builds the forward map, checks it, and records
what it resolved to; the later stages call :func:`build` again. That is the point
of it being a rung: it is seconds, and it fails on a scenario naming an arm that
was never trained, a readout the surrogate does not emit, or an observable body
that reads the wrong patient -- each of which otherwise surfaces from inside a
NUTS run, hours later and as something else.

**Scenario names are the corpus's, arm names are the campaign's, and they differ.**
``cohorts.yaml`` says ``gvax_neoadjuvant`` because that is who the patients are;
the simulator ran ``gvax_neoadjuvant_zheng2022`` because that is which protocol
was encoded. ``campaign.yaml`` maps between them. It is a naming table and
nothing else -- no scenario is dropped or added by it -- and it is spelt out in
full rather than guessed by prefix, since ``gvax_neoadjuvant`` also prefixes
``gvax_neoadjuvant_longterm``, which is a different experiment.

**A vpop scenario is an (arm, time) pair**, and this stage derives the set from
the corpus rather than declaring it: a cohort names its arm and each of its
readouts names its time. So the arms only ever have to emit what some published
number actually asks for, and an arm trained at the wrong readout time is refused
by name.

**eq:elig reads ONE arm's status head.** That is an assumption about this model,
not a fact about every model: it holds because the screen runs on theta before
the arms split, so the rejection outcome is a property of the patient rather than
of the protocol. Its observable consequence is that the arms agree about their
status vocabulary, which is checked below -- and only checked, because if they
disagreed the fix would be a per-scenario weight, which vpop does not provide and
this campaign would not know how to interpret.
"""
from __future__ import annotations

import dataclasses

import hashlib
import json
from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import config_dep, read_meta, sha256_config, stage_dir, write_meta
from campaign.stages import corpus as corpus_stage
from campaign.stages import prior as prior_stage
from campaign.stages import train as train_stage

__all__ = ["build", "run"]


def _scenarios(cfg: Config, corpus, specs):
    """The ``(arm, time)`` pairs this corpus asks for, and who reads which.

    Returns ``(pairs, scenario_of, extra)``: the scenario list, the readout ->
    scenario index map, and the extra columns each scenario's arm must emit.
    """
    alias = dict(cfg.mechanism["arms"])
    arm_of_cohort, unmapped = {}, set()
    for c in corpus.cohorts.cohorts:
        if len(c.scenarios) != 1:
            raise SystemExit(
                f"cohort {c.cohort_id!r} names {len(c.scenarios)} scenarios. A "
                f"contrast in the same patients is a legitimate corpus, and vpop "
                f"supports it, but the readout would then have to say which of "
                f"them it is taken against and nothing in this corpus does.")
        if c.scenarios[0] not in alias:
            unmapped.add(c.scenarios[0])
        else:
            arm_of_cohort[c.cohort_id] = alias[c.scenarios[0]]
    if unmapped:
        raise SystemExit(
            f"campaign.yaml's mechanism.arms does not name {sorted(unmapped)}, "
            f"which cohorts.yaml uses as scenarios. Known: {sorted(alias)}")

    cohort_of = {t.readout: t.cohort_id for t in corpus.targets}
    want = sorted({(arm_of_cohort[cohort_of[r]], float(specs[r]["time"]))
                   for r in specs})
    index = {p: i for i, p in enumerate(want)}
    scenario_of = {r: index[(arm_of_cohort[cohort_of[r]],
                             float(specs[r]["time"]))] for r in specs}
    # A precomposed readout is a column of its own arm, not a species, so it is
    # asked for only where some target reads it. Emitting it everywhere costs the
    # arms that cannot produce it their training rows.
    extra: dict[int, list[str]] = {}
    for r, spec in specs.items():
        if spec["precomposed"]:
            extra.setdefault(scenario_of[r], []).append(r)
    return want, scenario_of, {s: sorted(v) for s, v in extra.items()}


def build(cfg: Config):
    """The mechanism, and what it resolved to. Returns ``(Mechanism, parts)``."""
    import jax

    jax.config.update("jax_enable_x64", True)

    import jax.numpy as jnp

    from vpop.corpus import (GammaSpec, audit_gamma_design,
                             build_gamma_design)
    from vpop.model.mechanism import Measurement, Mechanism, Population
    from vpop.surrogate.emulator import Emulator, load_arm

    from readouts import build_h_fn, load_observables

    prior = prior_stage.load(cfg)
    corpus = corpus_stage.load(cfg)
    payload = corpus_stage.load_readouts(cfg)
    specs, aux = payload["readouts"], payload["auxiliary"]

    read_meta(cfg, "train")
    arms = {a: load_arm(cfg.out / "train" / f"emulator_{a}.npz")
            for a in train_stage.arm_names(cfg)}

    # The prior's order, exactly. Stage 4 takes the pool's parameter order and
    # the pool was drawn from the prior, so this holds by construction; it is
    # checked because a permutation is silent -- every array keeps its shape and
    # every value stays plausible while each coordinate means something else.
    for name, arm in arms.items():
        if tuple(arm.param_names) != tuple(prior.names):
            wrong = next(i for i, (a, b) in enumerate(
                zip(arm.param_names, prior.names)) if a != b)
            raise SystemExit(
                f"arm {name!r} reads parameter {wrong} as "
                f"{arm.param_names[wrong]!r} where the prior has "
                f"{prior.names[wrong]!r}. The pool and the surrogate disagree "
                f"about what theta is.")

    # The one observable consequence of reading a single arm's gate; see the
    # module docstring.
    vocab = {a: (arm.status_codes, arm.reject_codes) for a, arm in arms.items()}
    if len(set(vocab.values())) != 1:
        raise SystemExit(
            "the arms declare different status vocabularies:\n  "
            + "\n  ".join(f"{a}: status {s}, reject {r}"
                          for a, (s, r) in sorted(vocab.items()))
            + "\n\neq:elig reads one arm's head for the whole cloud, which is "
              "only right where the screen runs on theta before the arms split. "
              "Differing here says it does not, and the weight would have to be "
              "per scenario.")

    scenarios, scenario_of, extra = _scenarios(cfg, corpus, specs)
    obs = load_observables(cfg.inputs.observables)
    states = list(obs.STATES)

    # Column order is the corpus's, so a target's readout and its Z row are read
    # off one list. Precomposed readouts sit past the shared block, in the order
    # `extra` declares, which is what makes their column index knowable here.
    order = tuple(sorted(specs))
    precomposed_col = {r: len(states) + extra[scenario_of[r]].index(r)
                       for r in order if specs[r]["precomposed"]}
    widths = [len(states) + len(extra.get(s, ())) for s in range(len(scenarios))]

    h_fn = build_h_fn(specs, order, states, obs.observables,
                      scenario_of=scenario_of, precomposed_col=precomposed_col,
                      widths=widths, aux_order=aux["names"])

    # eq:elig, from the diameter-space gate when `mechanism.gate` is on and from
    # the surrogate's status head otherwise. They answer the same question
    # differently and the gate is the better object here: enrolment is a window
    # on initial_tumour_diameter, so a net over the OTHER parameters predicts
    # the window and the diameter enters only through the comparison -- which
    # means the weight has no gradient in the coordinate the prior asserts and
    # both spans hold out. A status head takes all 271 and does, so the fit can
    # move it through the weight while the basis says it may not. See
    # vpop.surrogate.gate, and campaign/stages/gate.py for how it is fitted.
    #
    # It comes off the `gate` RUNG rather than a path in the config. A path is
    # what made borrowing the 2026-08d gate possible, and that one did not
    # transfer; the rung is fingerprinted by its own scores, so a retrained gate
    # re-triggers this stage where a rewritten file at the same path did not.
    from campaign.stages import gate as gate_stage

    gate = gate_stage.load(cfg)
    if gate is not None:
        print(f"  eq:elig      window on {prior.names[gate.gate_index]!r} from "
              f"the other {len(gate.keep)} parameters, sigma {gate.sigma:.4f}")

    surrogate = Emulator.of(
        arms, scenarios, states, order, h_fn,
        names=tuple(f"{a}@{t:g}" for a, t in scenarios),
        logit_readout=h_fn.logit_readout,
        # The arms agree about the screen, checked above, so which one is read
        # does not matter and the first is taken. Ignored when `gate` is set.
        gate_arm=scenarios[0][0],
        extra_outputs={s: tuple(v) for s, v in extra.items()})
    surrogate = dataclasses.replace(surrogate, gate=gate) if gate else surrogate

    # z is drawn once and frozen: eq:crn is a common-random-numbers
    # construction, so redrawing it per evaluation would make the likelihood
    # stochastic and NUTS would sample a different target at every step.
    z = np.random.default_rng(int(cfg.fit["seed"])).standard_normal(
        (int(cfg.fit["n_cloud"]), len(prior.names)))
    population = Population(L_R=jnp.asarray(prior.L_R), z=jnp.asarray(z),
                            logit=None if prior.logit is None
                            else jnp.asarray(prior.logit))

    # eq:disc is the direct, predeclared main-effect design. The factual target
    # context does not decide its own activation: fields, references and weights
    # are explicit method inputs in campaign.yaml. No centering, conditioning,
    # rank reduction, interactions or target partition occurs here.
    declared = cfg.mechanism["measurement"]
    gamma_spec = GammaSpec(
        active_fields=tuple(declared["active_fields"]),
        references=dict(declared["references"]),
        weights={name: float(value)
                 for name, value in declared["weights"].items()},
    )
    design = build_gamma_design(corpus.targets, gamma_spec)
    measurement = Measurement.of(
        design, {t.target_id: t.readout for t in corpus.targets},
        surrogate.readouts,
        # |S| = 0. eq:betaprior centres beta, so a lone free species gives
        # beta = 0 identically: declare the whole shared-denominator set, or none.
        beta_species=())

    mech = Mechanism(
        surrogate=surrogate, population=population, measurement=measurement,
        population_target=cfg.population_target)
    return mech, {"scenarios": scenarios, "arms": sorted(arms), "states": states,
                  "dim_gamma": measurement.X_gamma.shape[1],
                  "measurement": measurement,
                  "design": design, "design_audit": audit_gamma_design(design),
                  "extra": extra, "aux": aux["names"], "corpus": corpus,
                  "log_R_0": aux["log_R_0"], "sigma_R": aux["sigma_R"],
                  "prior": prior, "specs": specs}


def run(cfg: Config) -> Path:
    """Build the forward map, evaluate it once, and record what it resolved to."""
    import jax.numpy as jnp

    from vpop.model.predict import patient_cloud, readout_cloud

    mech, parts = build(cfg)
    out = stage_dir(cfg, "mechanism")
    prior, design = parts["prior"], parts["design"]
    mu_0, omega_0 = jnp.asarray(prior.mu_0), jnp.asarray(prior.omega_0)
    # eq:auxprior's centre, not zero. log R is a declared conversion sitting at
    # its prior mean, and R_total_to_free_IL10's mean is ln(10): evaluating at 0
    # would put the two Herremans readouts a factor of ten out and call it the
    # plug-in.
    log_R_0 = jnp.asarray(parts["log_R_0"])

    # One evaluation at the plug-in, which is the cheapest statement that the
    # whole chain runs: eq:crn draws, every arm's net answers, and every body
    # composes. A readout that is not finite here is not a bad fit, it is a
    # readout that cannot be fit at all.
    x = np.asarray(readout_cloud(mu_0, omega_0, jnp.zeros(0), mech, log_R_0))
    bad = [mech.surrogate.readouts[i]
           for i in np.flatnonzero(~np.isfinite(x).all(axis=0))]
    if bad:
        raise SystemExit(
            f"{len(bad)} readout(s) are not finite over the whole cloud at the "
            f"prior centre: {bad[:8]}. On a log channel that is a species the "
            f"net drove to zero or below; on a logit channel it is a fraction "
            f"outside (0, 1).")

    p_ok = np.asarray(mech.surrogate.p_ok(patient_cloud(mu_0, omega_0, mech)))

    write_meta(cfg, "mechanism", {
        # A hash of the whole wiring, not a prefix of it: what identifies this
        # artifact is the scenario set, the readout order and Z's columns
        # together, and two of those differ only late in their text.
        "fingerprint": hashlib.sha256(json.dumps(
            [mech.population_target, parts["scenarios"],
             list(mech.surrogate.readouts), list(design.columns)],
            sort_keys=True).encode()).hexdigest()[:16],
        "reads": {"stage:prior": read_meta(cfg, "prior")["fingerprint"],
                  "stage:corpus": read_meta(cfg, "corpus")["fingerprint"],
                  "stage:train": read_meta(cfg, "train")["fingerprint"],
                  "config:mechanism": sha256_config(cfg, "mechanism"),
                  # By its SCORES, so a retrained gate re-triggers this rung.
                  # Absent when eq:elig runs on the status head, which is the
                  # honest record: no gate was read.
                  **({"stage:gate": read_meta(cfg, "gate")["fingerprint"]}
                     if cfg.mechanism["gate"] else {}),
                  # fit.n_cloud and fit.seed draw eq:crn's frozen z
                  # Only the keys this stage READS. eq:crn's cloud is
                  # n_cloud patients at a frozen seed; how long a chain then
                  # runs on it is not an input to building it, and hashing
                  # the whole section made every smoke rebuild this.
                  **config_dep(cfg, "fit", ("n_cloud", "seed"))},
        "scenarios": [{"arm": a, "time": t} for a, t in parts["scenarios"]],
        "extra_outputs": {str(k): v for k, v in parts["extra"].items()},
        "n_readouts": len(mech.surrogate.readouts),
        "n_targets": mech.measurement.n_targets,
        "n_cloud": int(mech.population.n_cloud),
        "n_params": len(prior.names),
        "population_target": mech.population_target,
        "auxiliary": parts["aux"],
        "measurement_design": {
            "active_fields": list(design.spec.active_fields),
            "references": dict(design.spec.references),
            "weights": dict(design.spec.weights),
            "columns": [list(column) for column in design.columns],
            **parts["design_audit"],
        },
        "eligibility_model_at_centre": {
            "used_in_likelihood": mech.population_target == "source",
            "mean": float(p_ok.mean()),
            "p10": float(np.percentile(p_ok, 10))},
    })

    print(f"mechanism      {len(mech.surrogate.readouts)} readouts, "
          f"{mech.measurement.n_targets} targets, {mech.population.n_cloud} "
          f"patients, {len(prior.names)} parameters, "
          f"target {mech.population_target}")
    for i, (a, t) in enumerate(parts["scenarios"]):
        mark = f"  +{parts['extra'][i]}" if i in parts["extra"] else ""
        print(f"  scenario {i}   {a} @ {t:g} d{mark}")
    audit = parts["design_audit"]
    print(f"  X_gamma      {design.shape}  {list(design.columns)}")
    print(f"               rank {audit['rank']}, "
          f"singletons {list(audit['singletons'])}, "
          f"constant direction {audit['has_constant_direction']}")
    use = "used by the likelihood" if mech.population_target == "source" else \
          "diagnostic only; not used by the likelihood"
    print(f"  eligibility  head at the prior centre: mean {p_ok.mean():.3f}, "
          f"p10 {np.percentile(p_ok, 10):.3f} ({use})")
    print(f"  -> {out}")
    return out
