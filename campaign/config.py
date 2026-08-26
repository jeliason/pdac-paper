"""What THIS campaign reads, and what its config may say.

One of the two files a different project rewrites; :mod:`campaign.ladder` is the
half it copies unchanged. Everything below is pdac: eleven paths and seven
sections of ``campaign.yaml``.

**Every knob that is not in ``campaign.yaml`` is settled, not missing.** The
driver this folder replaces carried 35 flags, 19 of which were experiments that
had already been decided; each of those now sits in code with the measurement
that settled it written beside it. A number that belongs in the YAML is one a
reader of the paper could reasonably want to change: how big the pool is, how
long the chain runs, how wide the priors are. A number that does not is one where
a different value is simply wrong, and the comment says why.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from vpop.ladder import (Inputs, load_yaml, resolve_inputs,
                             validate_sections)

__all__ = ["ROOT_INPUTS", "SCHEMA", "Config", "load_config"]


#: The whole dependency surface on the checkout, resolved at once. A stage reads
#: these, the target YAMLs, and the artifacts of the stages before it -- nothing
#: else, and none of them falls back to a default.
ROOT_INPUTS = (
    # -- stage 0, the prior
    ("priors_csv", "parameters/pdac_priors.csv", True),
    ("submodel_priors", "parameters/submodel_priors.yaml", True),
    ("derived_priors", "parameters/derived_priors.yaml", True),
    ("omega_roles", "parameters/omega_priors.csv", True),
    ("omega_axes", "parameters/omega_axes.yaml", True),
    ("omega_loadings", "parameters/elicitation/drivers/loadings.json", True),
    ("omega_votes", "parameters/elicitation/role/votes.json", False),
    # -- stages 5-6, the corpus and what reads it
    ("auxiliary_config", "campaign/auxiliary_config.yaml", True),
    ("observables", "campaign/generated/observables.py", True),
    ("cohorts", "corpus/cohorts.yaml", True),
    ("targets_dir", "corpus", True),
)

#: Every section ``campaign.yaml`` may declare, and the keys inside it. Unknown
#: keys are refused rather than ignored; see :func:`~campaign.ladder.validate_sections`.
SCHEMA = {
    "pool": ("n_design", "n_score", "seed"),
    # The two cluster rungs are not run from here, but WHICH campaign they wrote
    # is a number this driver reads: `tag` decides the five directories the
    # simulator fills and the reduce then looks in, and pointing at a different
    # one is as much a change of input as editing a widths file. Without it here
    # neither rung could record what it consumed, so neither could ever be
    # skipped and the ladder would re-print its barrier forever.
    "simulate": ("tag", "pool_root"),
    # `reject_codes` is split by WHICH SIDE of the enrolment window refused a
    # draw, because the gate fits an interval and each end needs its own
    # supervision. Their union is the set the status head reads as "ineligible",
    # so nothing is lost by the split and the campaign now states what it always
    # knew. See campaign.yaml for what each code is.
    "surrogate": ("min_r2", "reject_below", "reject_above", "max_epochs"),
    "gate": ("hidden", "max_epochs"),
    "corpus": ("precomposed",),
    "mechanism": ("arms", "gate", "population_target", "measurement"),
    # `hold` is gone: it named the parameters the corpus may not infer, which is
    # what the `asserted` section below now says once, for the prior, the two
    # spans and the gate's axis together. Two lists of the same thing is a
    # disagreement waiting to happen and the failure is silent -- a gate reading
    # an axis the fit is free to move puts back exactly the gradient it exists
    # to remove, with every number still plausible.
    "fit": ("n_cloud", "n_boot", "n_diff", "basis_rank", "u_basis_rank",
            "chains", "warmup", "samples", "seed", "max_doublings", "jitter",
            "pin_discrepancy"),
    "prior": ("tau_s", "tau_u", "sigma_a", "sigma_b", "tau_beta", "tau_eta"),
    "emit": ("n_patients", "draws", "gate", "seed", "show"),
}


@dataclass(frozen=True)
class Config:
    """``campaign.yaml``, resolved. Paths are absolute by the time you see them."""

    root: Path
    out: Path
    pool: dict[str, Any]
    simulate: dict[str, Any]
    surrogate: dict[str, Any]
    corpus: dict[str, Any]
    mechanism: dict[str, Any]
    fit: dict[str, Any]
    prior: dict[str, Any]
    gate: dict[str, Any]
    emit: dict[str, Any]
    #: Parameter -> the marginal this project STATES for it. Free-form because
    #: the keys are parameter names, so `validate_sections` cannot enumerate
    #: them; `vpop.prior.Prior` checks each one names a parameter, which is the
    #: check that matters.
    asserted: dict[str, Any]
    #: The sections as written, for the run log and the artifact meta. A run has
    #: to be able to say what it was configured with, not only what it did.
    raw: dict[str, Any]

    @property
    def inputs(self) -> Inputs:
        return resolve_inputs(self.root, ROOT_INPUTS)

    @property
    def reject_codes(self) -> tuple[int, ...]:
        """Both sides of the enrolment window, which is what the STATUS HEAD
        reads: it answers eligible-or-not and has no notion of which end."""
        return tuple(sorted({*self.surrogate["reject_below"],
                             *self.surrogate["reject_above"]}))

    @property
    def gated(self) -> str | None:
        """The one asserted parameter eq:elig's window is on, or None.

        At most one: the window is an interval on a single axis, and a second
        `gated: true` would silently pick whichever the YAML happened to order
        first.
        """
        named = [k for k, v in self.asserted.items() if v.get("gated")]
        if len(named) > 1:
            raise SystemExit(
                f"asserted marks {sorted(named)} as gated. eq:elig's window is "
                f"an interval on ONE axis; two would resolve by YAML order.")
        return named[0] if named else None

    @property
    def population_target(self) -> str:
        """The population eq:pop parameterizes: source or diagnosed patients.

        Legacy campaign files predate the declaration and therefore retain the
        historical source-population interpretation.  New campaigns should say
        which population they mean explicitly; the production YAML does.
        """
        target = str(self.mechanism.get("population_target", "source"))
        if target not in ("source", "diagnosed"):
            raise SystemExit(
                f"mechanism.population_target is {target!r}; expected 'source' "
                "or 'diagnosed'.")
        return target


def load_config(path: Path | str) -> Config:
    """Read and validate ``campaign.yaml``.

    ``root`` and ``out`` are resolved relative to the config FILE, so a campaign
    runs the same from anywhere and still names its checkout the same way.

    A small campaign may ``extends: other.yaml`` and override whole scalar keys
    or individual keys within a section.  This is used for short engineering
    fits: the variant states only what differs, so a scientific setting cannot
    quietly drift between two copied campaign files.
    """
    path = Path(path).resolve()
    raw = load_yaml(path)
    if "extends" in raw:
        parent_path = (path.parent / str(raw["extends"])).resolve()
        if parent_path == path:
            raise SystemExit(f"{path}: a campaign cannot extend itself")
        parent = load_yaml(parent_path)
        if "extends" in parent:
            raise SystemExit(
                f"{path}: nested campaign inheritance is not supported; "
                f"{parent_path} also declares extends")
        merged = dict(parent)
        for key, value in raw.items():
            if (key in merged and isinstance(merged[key], dict)
                    and isinstance(value, dict)):
                merged[key] = {**merged[key], **value}
            else:
                merged[key] = value
        raw = merged
    validate_sections(
        path, raw, SCHEMA, free=("root", "out", "asserted", "extends"))
    base = path.parent
    return Config(
        root=(base / raw.get("root", ".")).resolve(),
        out=(base / raw["out"]).expanduser().resolve() if "out" in raw
            else (base / "artifacts").resolve(),
        asserted={k: dict(v) for k, v in (raw.get("asserted") or {}).items()},
        raw=raw, **{s: dict(raw[s]) for s in SCHEMA},
    )
