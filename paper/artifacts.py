"""Reading a campaign's artifact directory, for the paper's figures and numbers.

Every script under ``paper/`` takes ``--artifacts DIR`` and goes through this
module, so re-pointing the manuscript at a new campaign is one path and not a
search-and-replace. That is the whole reason it exists: the fit is re-run, and a
paper whose numbers were typed in by hand has to be re-read sentence by sentence
to find out what moved.

A directory is accepted only if it looks like a campaign's ``out:`` -- at least
one stage subdirectory carrying a ``meta.json`` with a ``fingerprint``. A typo'd
path is then a refusal rather than a figure built from nothing.

**A stage that is absent is not an error here.** ``make_numbers.py`` records which
stages it found and emits only the keys it can compute; the LaTeX side is what
refuses, when the manuscript asks for a number that was never generated. A
half-built campaign should still produce the corpus figures.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

#: Where to look when neither ``--artifacts`` nor ``PAPER_ARTIFACTS`` is set.
#: The read-only mirror, not ``campaign.yaml``'s ``out:`` -- the prior is not
#: bit-reproducible across machines, so the laptop must never read a directory a
#: local campaign run could also write. See the mirror's ``PROVENANCE.md``.
DEFAULT = REPO / "artifacts" / "rockfish-mirror-2026-08"

STAGES = ("prior", "corpus", "pool", "reduce", "reduced", "train", "gate",
          "mechanism", "problem", "basis", "fit", "emit")


class Artifacts:
    """One campaign's stage directories, read lazily."""

    def __init__(self, root: Path):
        self.root = Path(root).resolve()
        if not self.root.is_dir():
            raise SystemExit(f"--artifacts: not a directory: {self.root}")
        found = [s for s in STAGES if (self.root / s / "meta.json").is_file()]
        if not found:
            raise SystemExit(
                f"--artifacts: no stage carries a meta.json under {self.root}\n"
                f"  expected one of: {', '.join(STAGES)}\n"
                f"  a campaign's out: directory, or a mirror of one")
        self.stages = tuple(found)

    def __repr__(self) -> str:
        return f"<Artifacts {self.root} stages={len(self.stages)}>"

    def has(self, stage: str) -> bool:
        return stage in self.stages

    def require(self, stage: str) -> Path:
        if stage not in self.stages:
            raise SystemExit(
                f"stage {stage!r} is not in {self.root}\n"
                f"  present: {', '.join(self.stages)}")
        return self.root / stage

    def meta(self, stage: str) -> dict:
        return json.loads((self.require(stage) / "meta.json").read_text())

    def fingerprints(self) -> dict:
        """``stage -> fingerprint``, the provenance a figure should carry.

        A figure that does not say which run it came from is the failure mode
        this whole arrangement exists to prevent, so this is cheap on purpose
        and every figure script stamps it.
        """
        return {s: self.meta(s).get("fingerprint", "?") for s in self.stages}

    def npz(self, stage: str, name: str):
        import numpy as np
        return np.load(self.require(stage) / name, allow_pickle=True)

    def rows(self) -> list[dict]:
        """``problem/rows.csv`` -- every fitted row, in the order V is blocked."""
        with open(self.require("problem") / "rows.csv") as fh:
            return list(csv.DictReader(fh))

    def corpus(self) -> dict:
        import yaml
        return yaml.safe_load((self.require("corpus") / "corpus.yaml").read_text())

    def posterior(self):
        """``fit/posterior.nc`` as ArviZ ``InferenceData``.

        Quote ``mu_pop`` and ``omega_pop``: on a reduced-rank fit ``mu`` holds
        the span's complement at ``mu_0``, the centre the likelihood conditioned
        on, while ``mu_pop`` restores that complement from its prior. Read
        convergence on ``mu_c``.
        """
        import arviz as az
        return az.from_netcdf(self.require("fit") / "posterior.nc")


def add_argument(parser) -> None:
    """The ``--artifacts`` flag, spelled the same way by every script here."""
    parser.add_argument(
        "--artifacts", type=Path, default=None, metavar="DIR",
        help=f"campaign artifact directory "
             f"(default: $PAPER_ARTIFACTS, else {DEFAULT.relative_to(REPO)})")


def resolve(args) -> Artifacts:
    root = args.artifacts or os.environ.get("PAPER_ARTIFACTS") or DEFAULT
    return Artifacts(Path(root))
