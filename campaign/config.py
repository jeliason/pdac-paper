"""Canonical PDAC prior/corpus inputs and simulation preparation settings."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from campaign.artifacts import (Inputs, load_yaml, resolve_inputs,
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
    # -- clinical evidence and generated observables
    ("auxiliary_config", "campaign/auxiliary_config.yaml", True),
    ("observables", "campaign/generated/observables.py", True),
    ("cohorts", "corpus/cohorts.yaml", True),
    ("targets_dir", "corpus", True),
)

# Inference settings belong to bayes-vpop-paper.
SCHEMA = {
    "pool": ("n_design", "n_score", "seed"),
    "simulate": ("tag", "pool_root"),
    "corpus": ("precomposed", "exclude_targets"),
    "mechanism": ("arms",),
}


@dataclass(frozen=True)
class Config:
    """``campaign.yaml``, resolved. Paths are absolute by the time you see them."""

    root: Path
    out: Path
    pool: dict[str, Any]
    simulate: dict[str, Any]
    corpus: dict[str, Any]
    mechanism: dict[str, Any]
    #: Parameter -> the marginal this project STATES for it. Free-form because
    #: the keys are parameter names, so `validate_sections` cannot enumerate
    #: them; `campaign.prior.Prior` checks each one names a parameter, which is the
    #: check that matters.
    asserted: dict[str, Any]
    #: The sections as written, for the run log and the artifact meta. A run has
    #: to be able to say what it was configured with, not only what it did.
    raw: dict[str, Any]

    @property
    def inputs(self) -> Inputs:
        return resolve_inputs(self.root, ROOT_INPUTS)


def load_config(path: Path | str) -> Config:
    """Read and validate ``campaign.yaml``.

    ``root`` and ``out`` are resolved relative to the config FILE, so a campaign
    runs the same from anywhere and still names its checkout the same way.

    A small campaign may ``extends: other.yaml`` and override whole scalar keys
    or individual keys within a section. A preparation variant states only
    what differs from the canonical inputs.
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
    sections = {s: dict(raw[s]) for s in SCHEMA}
    sections["simulate"]["pool_root"] = str(
        (base / sections["simulate"]["pool_root"]).expanduser().resolve())
    return Config(
        root=(base / raw.get("root", ".")).resolve(),
        out=(base / raw["out"]).expanduser().resolve() if "out" in raw
            else (base / "artifacts").resolve(),
        asserted={k: dict(v) for k, v in (raw.get("asserted") or {}).items()},
        raw=raw, **sections,
    )
