"""Locate the sibling QSP model checkout; MODEL_ROOT overrides the default.

Model synchronization reads MATLAB, SBML, and generated simulator resources
from this checkout. Canonical PDAC evidence and priors remain in pdac-paper.
"""
from __future__ import annotations

import os
from pathlib import Path

__all__ = ["MODEL_ROOT", "require"]

#: The model checkout. ``$MODEL_ROOT`` wins; otherwise the sibling checkout.
#: parents[1] is this checkout, parents[2] the directory holding both of them.
MODEL_ROOT = Path(os.environ.get("MODEL_ROOT")
                  or Path(__file__).resolve().parents[2] / "qspio-pdac")


def require(rel: str) -> Path:
    """A model-side path, or a refusal that says how to point at the checkout.

    Refuses rather than returning a path that does not exist, because the
    failure it guards against is a sync check reading nothing and reporting
    agreement -- which is how a check that compares two sides passes when it
    can only see one.
    """
    path = MODEL_ROOT / rel
    if not path.exists():
        raise SystemExit(
            f"{path} does not exist.\n\n"
            f"This reads the model checkout, which is a separate repository "
            f"since the 2026-08-19 split:\n"
            f"    git clone https://github.com/popellab/qspio-pdac.git "
            f"{MODEL_ROOT}\n"
            f"or set MODEL_ROOT to an existing checkout.")
    return path
