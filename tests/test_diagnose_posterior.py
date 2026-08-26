from types import SimpleNamespace

import numpy as np
import xarray as xr

from scripts.diagnose_posterior import _active_latent_variables


def test_active_latents_support_archived_and_current_discrepancy_sites():
    draws = np.arange(8, dtype=float).reshape(2, 4)
    posterior = xr.Dataset({
        "mu_c": (("chain", "draw", "mu_dim"), draws[..., None]),
        "alpha_gamma": (("chain", "draw", "gamma_dim"), draws[..., None]),
        "beta_raw": (("chain", "draw", "beta_dim"), draws[..., None]),
        "a": (("chain", "draw", "a_dim"), draws[..., None]),
        "b": (("chain", "draw", "b_dim"), draws[..., None]),
        "s": (("chain", "draw"), draws),
        # Pinned sites are recorded but must not count as sampled coordinates.
        "log_R": (("chain", "draw", "aux_dim"), np.zeros((2, 4, 1))),
        # Derived outputs are deliberately not latent candidates.
        "gamma": (("chain", "draw", "target"), draws[..., None]),
    })

    assert _active_latent_variables(SimpleNamespace(posterior=posterior)) == [
        "mu_c", "alpha_gamma", "beta_raw", "a", "b", "s",
    ]
