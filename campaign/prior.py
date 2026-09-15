"""PDAC prior arrays, validation, asserted margins, and NPZ storage."""

from __future__ import annotations
import numpy as np


class Prior:
    __slots__ = ("names", "mu_0", "L_sigma_1", "omega_0", "L_R", "logit", "asserted")

    def __init__(self, names, mu_0, L_sigma_1, omega_0, L_R, logit=None, asserted=()):
        self.names = tuple(names)
        self.mu_0 = np.asarray(mu_0, dtype=float)
        self.L_sigma_1 = np.asarray(L_sigma_1, dtype=float)
        self.omega_0 = np.asarray(omega_0, dtype=float)
        self.L_R = np.asarray(L_R, dtype=float)
        self.logit = None if logit is None else np.asarray(logit, dtype=bool)
        self.asserted = tuple((str(n) for n in asserted))
        self._check()

    def _check(self):
        P = len(self.names)
        for name, a, shape in (
            ("mu_0", self.mu_0, (P,)),
            ("omega_0", self.omega_0, (P,)),
            ("L_sigma_1", self.L_sigma_1, (P, P)),
            ("L_R", self.L_R, (P, P)),
        ):
            if a.shape != shape:
                raise ValueError(
                    f"{name} is {a.shape}, expected {shape} for {P} parameters"
                )
        if self.logit is not None and self.logit.shape != (P,):
            raise ValueError(
                f"logit is {self.logit.shape}, expected {(P,)} for {P} parameters. A zero-length mask is not 'no bounded margins'; pass None for that."
            )
        if np.any(self.omega_0 <= 0):
            raise ValueError("omega_0 has a non-positive width")
        for name, L in (("L_sigma_1", self.L_sigma_1), ("L_R", self.L_R)):
            if np.any(np.diag(L) <= 0) or np.any(np.triu(L, 1) != 0):
                raise ValueError(
                    f"{name} is not a lower-triangular Cholesky factor with a positive diagonal. Both are used as factors and never re-decomposed, so a full covariance passed here would be read as one and every draw would be wrong by its square."
                )
        if self.logit is not None and self.logit.shape != (P,):
            raise ValueError(f"logit mask is {self.logit.shape}, expected {(P,)}")
        d = np.linalg.norm(self.L_R, axis=1)
        if not np.allclose(d, 1.0, atol=1e-06):
            raise ValueError(
                f"L_R's rows have norms in [{d.min():.4g}, {d.max():.4g}], so it factors a covariance rather than a correlation. omega_0 already carries the scale and this would apply one twice."
            )
        stray = [n for n in self.asserted if n not in set(self.names)]
        if stray:
            raise ValueError(
                f"asserted names {stray}, which are not parameters of this prior. Every consumer resolves these to COLUMN INDICES -- the span they are held out of, the gate's axis -- so a name that resolves to nothing holds nothing and reports no error."
            )

    @property
    def n_params(self) -> int:
        return len(self.names)

    def assert_marginal(self, name: str, *, median: float, log_sd: float, omega: float):
        from bayes_vpop.population import logit_median_coords

        where = {n: j for j, n in enumerate(self.names)}
        if name not in where:
            raise ValueError(f"{name!r} is not a parameter of this prior")
        j = where[name]
        if not (median > 0 and log_sd > 0 and (omega > 0)):
            raise ValueError(
                f"{name}: median {median}, log_sd {log_sd} and omega {omega} are a lognormal's three positive numbers; none may be <= 0."
            )
        mu_j, _ = logit_median_coords(
            np.array([np.log(float(median))]),
            np.ones(1),
            None if self.logit is None else self.logit[j : j + 1],
        )
        mu_0 = self.mu_0.copy()
        mu_0[j] = mu_j[0]
        L = self.L_sigma_1.copy()
        L[j] *= float(log_sd) / np.linalg.norm(L[j])
        omega_0 = self.omega_0.copy()
        omega_0[j] = float(omega)
        return Prior(
            self.names,
            mu_0,
            L,
            omega_0,
            self.L_R,
            self.logit,
            asserted=tuple(dict.fromkeys(self.asserted + (name,))),
        )


def save_prior(path, prior: Prior):
    arrays = {
        "names": np.array(prior.names, dtype="U"),
        "mu_0": prior.mu_0,
        "L_sigma_1": prior.L_sigma_1,
        "omega_0": prior.omega_0,
        "L_R": prior.L_R,
    }
    if prior.logit is not None:
        arrays["logit"] = prior.logit
    if prior.asserted:
        arrays["asserted"] = np.array(prior.asserted, dtype="U")
    np.savez(path, **arrays)
    return path


def read_prior(path) -> Prior:
    with np.load(path, allow_pickle=False) as z:
        return Prior(
            names=tuple((str(s) for s in z["names"])),
            mu_0=z["mu_0"],
            L_sigma_1=z["L_sigma_1"],
            omega_0=z["omega_0"],
            L_R=z["L_R"],
            logit=z["logit"] if "logit" in z.files else None,
            asserted=tuple((str(s) for s in z["asserted"]))
            if "asserted" in z.files
            else (),
        )
