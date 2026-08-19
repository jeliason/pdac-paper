"""Where the model checkout is, for the code here that reads across the split.

The 2026-08-19 split left the QSP model in ``popellab/qspio-pdac`` and brought
the campaign, the corpus and the priors here. **Nothing the fit runs reads
across that boundary**: the eleven ``ROOT_INPUTS`` in :mod:`campaign.config` are
all in this checkout by construction, which is what makes the campaign runnable
from a clone of this repository alone.

What does read across is the sync checks, and they are the honest reason the
boundary needs a name. Each compares a model-side artifact against a paper-side
one -- ``parameters_PDAC.m`` against ``pdac_priors.csv``, ``param_all.xml`` and
``model_structure.json`` against the live priors, the SBML against the corpus's
arms -- so by construction they need both sides and belong to neither.

One module rather than an ``os.environ`` read per caller: the default is a
relative path between two checkouts, and a default spelled in eight places is
seven chances for them to disagree silently. Set ``MODEL_ROOT`` to override.

The default is ``../pdac-build`` and not ``../qspio-pdac`` even though the
repository was renamed, because the DIRECTORY is still called that in both
places that matter: ``~/Projects/pdac-build`` here, and ``~/qsp-projects/
pdac-build`` on Rockfish, where ``.qsp-hpc/credentials.yaml`` pins
``cpp.repo_path`` and ``cpp.binary_path`` to it. Renaming the checkout to match
the repository would break the simulator build to gain a tidier path.
"""
from __future__ import annotations

import os
from pathlib import Path

__all__ = ["MODEL_ROOT", "require"]

#: The model checkout. ``$MODEL_ROOT`` wins; otherwise the sibling checkout.
#: parents[1] is this checkout, parents[2] the directory holding both of them.
MODEL_ROOT = Path(os.environ.get("MODEL_ROOT")
                  or Path(__file__).resolve().parents[2] / "pdac-build")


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
            f"    git clone git@github.com:popellab/qspio-pdac.git "
            f"{MODEL_ROOT}\n"
            f"or set MODEL_ROOT to an existing checkout.")
    return path
